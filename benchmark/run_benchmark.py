#!/usr/bin/env python3
"""Reproducible simulation benchmark for CLIP-DART and competing methods.

    python benchmark/run_benchmark.py --out results/sim --reps 6 --jobs 2 \
        --flipper-tools /path/to/flipper/tools

For every (scenario, replicate) the driver
  1. simulates a dataset (seed = 1000 * scenario_index + replicate),
  2. runs the CLIP-DART variants (Python, in-process, timed),
  3. runs the R competitors (one Rscript call),
  4. only then joins the truth table and scores every method.
Rows are appended to <out>/scores.tsv; finished datasets are skipped on
re-runs, so the benchmark can be resumed.
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))
sys.path.insert(0, str(HERE))

from clipdart import DartConfig, make_dataset, run_dart  # noqa: E402
from clipdart.simulate import SimParams, simulate  # noqa: E402
from metrics import score_method  # noqa: E402

SCENARIOS: dict[str, dict] = {
    "baseline_n3":       {},
    "n2":                {"n_rep": 2},
    "n4":                {"n_rep": 4},
    "no_isoform_shift":  {"frac_iso_genes": 0.0},
    "high_isoform_shift": {"frac_iso_genes": 0.4},
    "no_shared_lysate":  {"shared_lysate_sd": 0.0},
    "lognormal_outliers": {"noise": "lognormal", "outlier_rate": 0.002},
    "null_baseline_n3":  {"global_null": True},
    "null_n2":           {"global_null": True, "n_rep": 2},
    "null_high_isoform": {"global_null": True, "frac_iso_genes": 0.4},
}

DART_VARIANTS: dict[str, dict] = {
    "dart":          dict(substrate_inference="posterior", reference="normal", substrate="adaptive", pair_covariance=True, prior_level="gene"),
    "dart_indep":    dict(substrate_inference="posterior", reference="normal", substrate="adaptive", pair_covariance=False, prior_level="gene"),
    "dart_wprior":   dict(substrate_inference="posterior", reference="normal", substrate="adaptive", pair_covariance=True, prior_level="window"),
    "dart_gene":     dict(substrate_inference="posterior", reference="normal", substrate="gene", pair_covariance=True),
    "dart_window":   dict(substrate_inference="posterior", reference="normal", substrate="window", pair_covariance=True),
    "dart_deseq2eb": dict(substrate_inference="posterior", reference="normal", substrate="adaptive", pair_covariance=True, prior_level="gene", eb_method="deseq2"),
    # robust EB p-values + Satterthwaite t reference
    "dart_robust_t": dict(substrate="adaptive", pair_covariance=True, prior_level="gene"),
    "dart_v02":      dict(substrate="adaptive", prior_level="gene"),   # = defaults: robust + t, no pair covariance
}

R_METHODS = ["deseq2_ip", "edger_ip", "deseq2_int", "deseq2_int_paired", "edger_int",
             "dewseq", "flipper_INg", "flipper_INf"]


def run_one(scen: str, si: int, rep: int, out: Path, flipper_tools: str, keep: bool,
            dart_only: bool = False) -> list[dict]:
    seed = 1000 * si + rep
    d = out / "datasets" / f"{scen}__r{rep}"
    d.mkdir(parents=True, exist_ok=True)
    params = SimParams(**SCENARIOS[scen])
    counts, samples, truth = simulate(params, seed=seed)
    counts.to_csv(d / "counts.tsv", sep="\t", index=False)
    samples.to_csv(d / "samples.tsv", sep="\t", index=False)
    truth.to_csv(d / "truth.tsv", sep="\t", index=False)        # read back only for scoring
    ds = make_dataset(counts, samples, "ctrl", "trt")
    res_tables: dict[str, pd.DataFrame] = {}
    times: dict[str, float] = {}
    for name, kw in DART_VARIANTS.items():
        t0 = time.time()
        r = run_dart(ds, DartConfig(**kw))
        times[name] = time.time() - t0
        tab = r.table.rename(columns={"log2FC_binding": "log2FC"})[["window_id", "log2FC", "pvalue", "padj"]]
        tab.to_csv(d / f"{name}.tsv", sep="\t", index=False)
        res_tables[name] = tab
        if name == "dart":
            (d / "dart.diagnostics.json").write_text(json.dumps(r.diagnostics, indent=1, default=float))
    rdir = d / "r"
    if not dart_only:  # otherwise reuse kept competitor outputs from an earlier run
        cmd = ["Rscript", str(HERE / "R" / "run_competitors.R"), str(d / "counts.tsv"), str(d / "samples.tsv"),
               str(rdir), "ctrl", "trt", ",".join(R_METHODS), flipper_tools, "10"]
        subprocess.run(cmd, check=False, stdout=subprocess.DEVNULL, stderr=open(d / "r.log", "w"))
    for m in R_METHODS:
        f = rdir / f"{m}.tsv"
        if f.exists():
            res_tables[m] = pd.read_csv(f, sep="\t", dtype={"window_id": str})
            times[m] = float((rdir / f"{m}.time").read_text())
    # ---- scoring (truth enters only here) ----
    universe = pd.Index(counts.loc[counts[ds.ip].sum(axis=1) >= 10, "window_id"])
    rows = []
    for m, tab in res_tables.items():
        s = score_method(tab, truth, universe)
        s.update(scenario=scen, rep=rep, seed=seed, method=m, runtime_sec=times.get(m, float("nan")))
        rows.append(s)
    missing = set(R_METHODS) - set(res_tables)
    for m in missing:
        rows.append(dict(scenario=scen, rep=rep, seed=seed, method=m, failed=1))
    if not keep:
        for f in ["counts.tsv"]:
            (d / f).unlink(missing_ok=True)
        shutil.rmtree(rdir, ignore_errors=True)
    return rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--reps", type=int, default=6)
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--scenarios", default=",".join(SCENARIOS))
    ap.add_argument("--flipper-tools", required=True)
    ap.add_argument("--keep", action="store_true", help="keep count tables and R outputs")
    ap.add_argument("--dart-only", action="store_true",
                    help="re-run only the CLIP-DART variants, reusing kept R outputs; writes scores_dart.tsv")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    score_f = out / ("scores_dart.tsv" if a.dart_only else "scores.tsv")
    done = {tuple(p.parent.name.rsplit("__r", 1)) for p in (out / "datasets").glob("*/scores_part.tsv")}
    done = {(sc, int(r)) for sc, r in done}
    names = list(SCENARIOS)
    jobs = [(s, names.index(s), r) for s in a.scenarios.split(",") for r in range(a.reps) if (s, r) not in done]
    (out / "benchmark_config.json").write_text(json.dumps(
        {"scenarios": {s: SimParams(**SCENARIOS[s]).to_dict() for s in names},
         "dart_variants": DART_VARIANTS, "r_methods": R_METHODS, "reps": a.reps}, indent=1, default=str))
    print(f"{len(jobs)} datasets to run", flush=True)
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        futs = {ex.submit(run_one, s, si, r, out, a.flipper_tools, a.keep or a.dart_only, a.dart_only): (s, r)
                for s, si, r in jobs}
        for f in as_completed(futs):
            s, r = futs[f]
            try:
                rows = f.result()
            except Exception as e:  # keep going; record failure
                print(f"[{s} r{r}] FAILED: {e!r}", flush=True)
                continue
            pd.DataFrame(rows).to_csv(out / "datasets" / f"{s}__r{r}" / "scores_part.tsv", sep="\t", index=False)
            print(f"[{s} r{r}] done", flush=True)
    # assemble with a fixed column set (metric columns differ between datasets)
    parts = [pd.read_csv(f, sep="\t") for f in sorted((out / "datasets").glob("*/scores_part.tsv"))]
    if parts:
        pd.concat(parts, ignore_index=True).to_csv(score_f, sep="\t", index=False)


if __name__ == "__main__":
    main()
