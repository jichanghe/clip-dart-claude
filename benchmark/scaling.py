#!/usr/bin/env python3
"""Runtime and peak-memory scaling.  Each method runs alone in a fresh
process on an otherwise idle machine; we record wall-clock time, the
method's own fit time (R: excludes interpreter start-up and package loading)
and the peak resident set size of the child process.

    python benchmark/scaling.py --out results/scaling --flipper-tools DIR
"""
from __future__ import annotations

import argparse
import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))
from clipdart.simulate import SimParams, simulate  # noqa: E402

SIZES = {"small": 500, "medium": 2000, "large": 8000}
R_METHODS = ["deseq2_ip", "edger_ip", "deseq2_int", "deseq2_int_paired", "edger_int", "dewseq",
             "flipper_INg", "flipper_INf"]

MEASURE = r"""
import resource, subprocess, sys, time, json
t0 = time.time()
rc = subprocess.run(sys.argv[1:], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode
wall = time.time() - t0
print(json.dumps({"rc": rc, "wall": wall,
                  "maxrss_mb": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024}))
"""


def measure(cmd: list[str]) -> dict:
    out = subprocess.run([sys.executable, "-c", MEASURE, *cmd], capture_output=True, text=True,
                         env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"))
    return json.loads(out.stdout.strip().splitlines()[-1])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--flipper-tools", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for size, ng in SIZES.items():
        d = out / size
        d.mkdir(exist_ok=True)
        counts, samples, _ = simulate(SimParams(n_genes=ng, n_rep=3), seed=777)
        counts.to_csv(d / "counts.tsv", sep="\t", index=False)
        samples.to_csv(d / "samples.tsv", sep="\t", index=False)
        n_tested = int((counts[[c for c in counts.columns if "_IP_" in c]].sum(axis=1) >= 10).sum())
        for variant, extra in (("dart", []), ("dart_indep", ["--no-pair-covariance"]),
                               ("dart_window", ["--substrate", "window"])):
            res = measure(["clipdart", "run", "--counts", str(d / "counts.tsv"), "--samples",
                           str(d / "samples.tsv"), "--control", "ctrl", "--treatment", "trt",
                           "--out", str(d / f"{variant}.tsv"), *extra])
            fit = json.loads((d / f"{variant}.diagnostics.json").read_text())["runtime_sec"]
            rows.append(dict(size=size, n_windows=len(counts), n_tested=n_tested, method=variant,
                             fit_sec=fit, **res))
            print(rows[-1], flush=True)
        for m in R_METHODS:
            res = measure(["Rscript", str(HERE / "R" / "run_competitors.R"), str(d / "counts.tsv"),
                           str(d / "samples.tsv"), str(d / "r"), "ctrl", "trt", m, a.flipper_tools, "10"])
            tf = d / "r" / f"{m}.time"
            fit = float(tf.read_text()) if tf.exists() else float("nan")
            rows.append(dict(size=size, n_windows=len(counts), n_tested=n_tested, method=m, fit_sec=fit, **res))
            print(rows[-1], flush=True)
        (d / "counts.tsv").unlink()
    pd.DataFrame(rows).to_csv(out / "scaling.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
