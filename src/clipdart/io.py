"""Input parsing and validation."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

REQUIRED_SAMPLE_COLS = ("sample", "condition", "assay")


@dataclass
class Dataset:
    counts: pd.DataFrame          # one row per window; annotation + count columns
    samples: pd.DataFrame         # sample sheet
    window_col: str
    gene_col: str
    ip: list[str]                 # IP library columns
    inp: list[str]                # input (SMI) library columns
    control: str
    treatment: str

    def cond_vector(self, cols: list[str]) -> np.ndarray:
        s = self.samples.set_index("sample")
        return (s.loc[cols, "condition"].astype(str).values == self.treatment).astype(float)

    def batch_matrix(self, cols: list[str], batch_col: str | None) -> np.ndarray | None:
        if batch_col is None:
            return None
        s = self.samples.set_index("sample")
        b = s.loc[cols, batch_col].astype(str)
        levels = sorted(b.unique())
        if len(levels) < 2:
            return None
        return np.column_stack([(b.values == lv).astype(float) for lv in levels[1:]])


def read_inputs(counts_path: str, samples_path: str, control: str, treatment: str,
                window_col: str = "window_id", gene_col: str = "gene_id") -> Dataset:
    counts = pd.read_csv(counts_path, sep="\t", dtype={window_col: str, gene_col: str})
    samples = pd.read_csv(samples_path, sep="\t", dtype={"sample": str, "condition": str})
    return make_dataset(counts, samples, control, treatment, window_col, gene_col)


def make_dataset(counts: pd.DataFrame, samples: pd.DataFrame, control: str, treatment: str,
                 window_col: str = "window_id", gene_col: str = "gene_id") -> Dataset:
    for c in REQUIRED_SAMPLE_COLS:
        if c not in samples.columns:
            raise ValueError(f"sample sheet lacks required column '{c}'")
    for c in (window_col, gene_col):
        if c not in counts.columns:
            raise ValueError(f"count table lacks required column '{c}'")
    samples = samples.copy()
    samples["condition"] = samples["condition"].astype(str)
    samples["assay"] = samples["assay"].str.upper().replace({"INPUT": "IN", "SMI": "IN", "CLIP": "IP"})
    bad = set(samples["assay"]) - {"IP", "IN"}
    if bad:
        raise ValueError(f"assay must be IP or IN (got {sorted(bad)})")
    conds = set(samples["condition"])
    for c in (control, treatment):
        if c not in conds:
            raise ValueError(f"condition '{c}' not in sample sheet (have {sorted(conds)})")
    samples = samples[samples["condition"].isin([control, treatment])].reset_index(drop=True)
    missing = [s for s in samples["sample"] if s not in counts.columns]
    if missing:
        raise ValueError(f"samples missing from count table: {missing}")
    if counts[window_col].duplicated().any():
        raise ValueError("window identifiers are not unique")
    ip = samples.loc[samples.assay == "IP", "sample"].tolist()
    inp = samples.loc[samples.assay == "IN", "sample"].tolist()
    for assay, cols in (("IP", ip), ("IN", inp)):
        sub = samples[samples["sample"].isin(cols)]
        n = sub.groupby("condition").size()
        if (n.reindex([control, treatment]).fillna(0) < 2).any():
            raise ValueError(f"need >= 2 {assay} libraries per condition (have {n.to_dict()})")
    vals = counts[ip + inp].to_numpy()
    if not np.issubdtype(vals.dtype, np.number) or (vals < 0).any() or np.any(np.mod(vals, 1) != 0):
        raise ValueError("counts must be non-negative integers")
    if counts[gene_col].isna().any():
        raise ValueError(f"missing values in '{gene_col}'")
    return Dataset(counts.reset_index(drop=True), samples, window_col, gene_col, ip, inp, control, treatment)
