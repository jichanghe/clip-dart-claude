#!/usr/bin/env python3
"""Re-score every kept benchmark dataset from the saved method outputs.

    python benchmark/rescore.py results/sim

Writes <dir>/scores.tsv afresh (one row per dataset x method, with a fixed
column set), using the same metrics as run_benchmark.py.
"""
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from metrics import score_method  # noqa: E402
from run_benchmark import DART_VARIANTS, R_METHODS, SCENARIOS  # noqa: E402


def main(root: str) -> None:
    root = Path(root)
    names = list(SCENARIOS)
    rows = []
    for d in sorted((root / "datasets").iterdir()):
        scen, rep = d.name.rsplit("__r", 1)
        rep = int(rep)
        counts = pd.read_csv(d / "counts.tsv", sep="\t", dtype={"window_id": str})
        truth = pd.read_csv(d / "truth.tsv", sep="\t", dtype={"window_id": str})
        ip = [c for c in counts.columns if "_IP_" in c]
        universe = pd.Index(counts.loc[counts[ip].sum(axis=1) >= 10, "window_id"])
        for m in list(DART_VARIANTS) + R_METHODS:
            f = d / f"{m}.tsv" if m in DART_VARIANTS else d / "r" / f"{m}.tsv"
            row = dict(scenario=scen, rep=rep, seed=1000 * names.index(scen) + rep, method=m)
            if not f.exists():
                rows.append(row | {"failed": 1})
                continue
            tab = pd.read_csv(f, sep="\t", dtype={"window_id": str})
            row |= score_method(tab, truth, universe)
            tf = d / "r" / f"{m}.time"
            if tf.exists():
                row["runtime_sec"] = float(tf.read_text())
            row["failed"] = 0
            rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(root / "scores.tsv", sep="\t", index=False)
    print(df.groupby("scenario")["rep"].nunique().to_dict(), "failed:", int(df["failed"].sum()))


if __name__ == "__main__":
    main(sys.argv[1])
