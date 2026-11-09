#!/usr/bin/env python3
"""Real-data analyses on the public NONO eCLIP example (Flipper repository).

    python benchmark/real/run_real.py --data data/nono --out results/real \
        --flipper-tools /path/to/flipper/tools

Contrasts
  real      10R vs DMSO (2 IP + 2 SMI per condition)
  mock1     {DMSO rep1, 10R rep2} vs {10R rep1, DMSO rep2}: condition and
            replicate index both balanced -> no true binding difference
            expected (IP/input pairing within each lysate is preserved)
  mock2     {DMSO rep1, 10R rep1} vs {DMSO rep2, 10R rep2}: condition
            balanced but replicate batch confounded -> any differences are
            replicate/batch effects (a stress test, not a pure null)
Outputs per contrast: <out>/<contrast>/<method>.tsv and a summary table.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "src"))
sys.path.insert(0, str(HERE.parent))
from clipdart import DartConfig, make_dataset, run_dart  # noqa: E402
from run_benchmark import DART_VARIANTS as _DV, R_METHODS  # noqa: E402

# real data: also try IP size factors from background windows (closest to
# Flipper's hierarchical IP normalisation)
DART_VARIANTS = dict(_DV, dart_bgnorm=dict(substrate="adaptive", pair_covariance=True,
                                           prior_level="gene", ip_norm="background"))


def relabel(samples: pd.DataFrame, mapping: dict) -> pd.DataFrame:
    s = samples.copy()
    key = list(zip(s.condition, s.replicate))
    s["condition"] = [mapping[k][0] for k in key]
    s["replicate"] = [mapping[k][1] for k in key]
    return s


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--flipper-tools", required=True)
    a = ap.parse_args()
    data, out = Path(a.data), Path(a.out)
    counts = pd.read_csv(data / "counts.tsv", sep="\t", dtype={"window_id": str, "gene_id": str})
    counts["feature_id"] = counts["base_feature_id"].astype(str)
    samples = pd.read_csv(data / "samples.tsv", sep="\t")
    contrasts = {
        "real": (samples, "DMSO", "10R"),
        "mock1": (relabel(samples, {("DMSO", 1): ("A", 1), ("10R", 2): ("A", 2),
                                    ("10R", 1): ("B", 1), ("DMSO", 2): ("B", 2)}), "A", "B"),
        "mock2": (relabel(samples, {("DMSO", 1): ("A", 1), ("10R", 1): ("A", 2),
                                    ("DMSO", 2): ("B", 1), ("10R", 2): ("B", 2)}), "A", "B"),
    }
    summary = []
    for name, (smp, ctrl, trt) in contrasts.items():
        d = out / name
        d.mkdir(parents=True, exist_ok=True)
        # rename count columns so that sample names carry the (new) labels
        ren = {r.sample: f"{r.condition}_{r.assay}_{r.replicate}" for r in smp.itertuples()}
        cnt = counts.rename(columns=ren)
        smp2 = smp.assign(sample=smp["sample"].map(ren))
        cnt.to_csv(d / "counts.tsv", sep="\t", index=False)
        smp2.to_csv(d / "samples.tsv", sep="\t", index=False)
        ds = make_dataset(cnt, smp2, ctrl, trt)
        for m, kw in DART_VARIANTS.items():
            t0 = time.time()
            r = run_dart(ds, DartConfig(**kw))
            secs = time.time() - t0
            r.table.to_csv(d / f"{m}.full.tsv", sep="\t", index=False)
            r.table.rename(columns={"log2FC_binding": "log2FC"})[["window_id", "log2FC", "pvalue", "padj"]] \
                .to_csv(d / f"{m}.tsv", sep="\t", index=False)
            (d / f"{m}.time").write_text(f"{secs:.4f}")
            if m == "dart":
                (d / "dart.diagnostics.json").write_text(json.dumps(r.diagnostics, indent=1, default=float))
        subprocess.run(["Rscript", str(HERE.parent / "R" / "run_competitors.R"), str(d / "counts.tsv"),
                        str(d / "samples.tsv"), str(d), ctrl, trt, ",".join(R_METHODS), a.flipper_tools, "10"],
                       check=False, stdout=subprocess.DEVNULL, stderr=open(d / "r.log", "w"))
        for m in list(DART_VARIANTS) + R_METHODS:
            f = d / f"{m}.tsv"
            if not f.exists():
                summary.append(dict(contrast=name, method=m, failed=1))
                continue
            t = pd.read_csv(f, sep="\t")
            p = t["pvalue"].to_numpy(float)
            summary.append(dict(contrast=name, method=m, n_tested=int(np.isfinite(p).sum()),
                                calls_0_05=int(np.nansum(t["padj"] < 0.05)),
                                calls_0_1=int(np.nansum(t["padj"] < 0.1)),
                                frac_p_lt_0_05=float(np.nanmean(p < 0.05)),
                                frac_p_lt_0_01=float(np.nanmean(p < 0.01)),
                                runtime_sec=float((d / f"{m}.time").read_text())))
        (d / "counts.tsv").unlink()
    pd.DataFrame(summary).to_csv(out / "summary.tsv", sep="\t", index=False)
    print(pd.DataFrame(summary).to_string())


if __name__ == "__main__":
    main()
