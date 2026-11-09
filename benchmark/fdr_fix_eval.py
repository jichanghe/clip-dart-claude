#!/usr/bin/env python3
"""Re-run CLIP-DART inference variants on the saved simulation datasets and score them."""
import sys, time
from pathlib import Path
import pandas as pd
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src")); sys.path.insert(0, str(HERE))
from clipdart import DartConfig, make_dataset, run_dart
from metrics import score_method

VARIANTS = {
    "dart":               dict(substrate_inference="posterior", reference="normal"),
    "dart_indep":         dict(substrate_inference="posterior", reference="normal", pair_covariance=False),
    "dart_robust":        dict(substrate_inference="robust", reference="normal"),
    "dart_robust_indep":  dict(substrate_inference="robust", reference="normal", pair_covariance=False),
    "dart_t":             dict(substrate_inference="posterior", reference="t"),
    "dart_robust_t":      dict(substrate_inference="robust", reference="t"),
    "dart_robust_t_indep": dict(substrate_inference="robust", reference="t", pair_covariance=False),
}
import os
only = os.environ.get("VARIANTS")
if only:
    VARIANTS = {k: v for k, v in VARIANTS.items() if k in only.split(",")}
root = Path(sys.argv[1]); out = Path(sys.argv[2]); rows = []
for d in sorted((root / "datasets").iterdir()):
    counts = pd.read_csv(d / "counts.tsv", sep="\t"); samples = pd.read_csv(d / "samples.tsv", sep="\t")
    truth = pd.read_csv(d / "truth.tsv", sep="\t")
    universe = pd.Index(counts.loc[counts[[c for c in counts.columns if "_IP_" in c]].sum(axis=1) >= 10, "window_id"])
    ds = make_dataset(counts, samples, "ctrl", "trt")
    scen, rep = d.name.split("__r")
    for name, kw in VARIANTS.items():
        t0 = time.time()
        r = run_dart(ds, DartConfig(**kw)).table.rename(columns={"log2FC_binding": "log2FC"})
        sc = score_method(r[["window_id", "log2FC", "pvalue", "padj"]], truth, universe)
        rows.append(dict(scenario=scen, rep=int(rep), method=name, runtime_sec=time.time() - t0, **sc))
    print(d.name, flush=True)
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
