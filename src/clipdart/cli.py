"""Command-line interface:  clipdart {run,simulate} ..."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__


def _cmd_run(a: argparse.Namespace) -> int:
    from .io import read_inputs
    from .model import DartConfig, gene_level, run_dart

    ds = read_inputs(a.counts, a.samples, a.control, a.treatment, a.window_col, a.gene_col)
    cfg = DartConfig(substrate=a.substrate, ip_norm=a.ip_norm, min_ip_count=a.min_ip_count,
                     independent_filtering=not a.no_independent_filtering, alpha_target=a.alpha,
                     batch_col=a.batch_col, eb_method=a.eb_method,
                     calibrate_usage=a.calibrate_usage, prior_level=a.prior_level,
                     pair_covariance=a.pair_covariance,
                     substrate_inference=a.substrate_inference, reference=a.reference)
    res = run_dart(ds, cfg)
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    res.table.to_csv(out, sep="\t", index=False, float_format="%.6g")
    diag_path = Path(a.diagnostics) if a.diagnostics else out.with_suffix(".diagnostics.json")
    diag_path.write_text(json.dumps(res.diagnostics, indent=2, default=float))
    if a.gene_out:
        gene_level(res.table, ds.gene_col).to_csv(a.gene_out, sep="\t", index=False, float_format="%.6g")
    d = res.diagnostics
    print(f"[clipdart] tested {d['n_windows_tested']} windows in {d['runtime_sec']} s; "
          f"padj<0.05: {d['n_padj_lt_0.05']}, padj<0.1: {d['n_padj_lt_0.1']}", file=sys.stderr)
    return 0


def _cmd_simulate(a: argparse.Namespace) -> int:
    from .simulate import SimParams, simulate

    p = SimParams()
    for kv in a.set or []:
        k, v = kv.split("=", 1)
        if not hasattr(p, k):
            raise SystemExit(f"unknown simulation parameter: {k}")
        cur = getattr(p, k)
        setattr(p, k, type(cur)(v) if not isinstance(cur, bool) else v.lower() in ("1", "true", "yes"))
    counts, samples, truth = simulate(p, seed=a.seed)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    counts.to_csv(out / "counts.tsv", sep="\t", index=False)
    samples.to_csv(out / "samples.tsv", sep="\t", index=False)
    truth.to_csv(out / "truth.tsv", sep="\t", index=False)
    (out / "sim_params.json").write_text(json.dumps(p.to_dict() | {"seed": a.seed}, indent=2))
    print(f"[clipdart] simulated {len(counts)} windows / {counts.gene_id.nunique()} genes -> {out}", file=sys.stderr)
    return 0


def _cmd_shift_check(a: argparse.Namespace) -> int:
    import pandas as pd

    from .shiftcheck import GRID, parts_from_windows, recommend, share_shift

    counts = pd.read_csv(a.counts, sep="\t")
    smp = pd.read_csv(a.samples, sep="\t")
    smp = smp[smp["assay"].astype(str).str.upper().isin(["IN", "INPUT", "SMINPUT"])]
    smp = smp[smp["condition"].astype(str).isin([a.control, a.treatment])]
    if smp.empty:
        raise SystemExit("no input libraries for the two conditions (samples need assay IN)")
    libs = smp["sample"].astype(str).tolist()
    missing = [x for x in libs if x not in counts.columns]
    if missing:
        raise SystemExit(f"input libraries missing from counts: {missing}")
    trt = (smp["condition"].astype(str) == a.treatment).astype(int).to_numpy()
    if trt.sum() < 1 or (1 - trt).sum() < 1:
        raise SystemExit("need at least one input library per condition")
    block = smp[a.block_col].astype(str).to_numpy() if a.block_col else None
    if a.feature_col not in counts.columns:
        raise SystemExit(f"counts table has no '{a.feature_col}' column (feature = exon/intron id)")
    feat, win = parts_from_windows(counts, libs, a.window_col, a.feature_col, a.gene_col)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    summ = {}
    for level, (ids, A, B) in (("feature", feat), ("window", win)):
        r = share_shift(A, B, trt, block=block, ids=ids, level=level)
        r.table.to_csv(out / f"{level}_shifts.tsv.gz", sep="\t", index=False, float_format="%.6g")
        summ[level] = r.summary() | {"mixture_grid_log2": GRID.tolist(), "mixture_weights": r.weights.tolist(),
                                     "extra_binomial_var_by_depth_bin": r.sigma2}
    summ["recommendation"] = recommend(summ["window"]["frac_abs_gt_1"], summ["feature"]["frac_abs_gt_1"])
    (out / "shift_summary.json").write_text(json.dumps(summ, indent=2))
    for level in ("feature", "window"):
        s = summ[level]
        print(f"[clipdart] {level}: {s['n']} tested, {100 * s['frac_abs_gt_1']:.1f}% estimated to change input "
              f"share >2-fold ({s['n_fdr10']} at FDR 10%)", file=sys.stderr)
    print(f"[clipdart] input-shift level: {summ['recommendation']}", file=sys.stderr)
    return 0


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="clipdart", description="CLIP-DART-Claude: differential RBP binding "
                                 "(Decomposed, Adaptive-Resolution Test)")
    ap.add_argument("--version", action="version", version=f"clipdart {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("run", help="test for differential binding")
    r.add_argument("--counts", required=True, help="TSV: one row per window; window id, gene id, count columns")
    r.add_argument("--samples", required=True, help="TSV: sample, condition, assay (IP|IN)[, replicate, batch]")
    r.add_argument("--control", required=True)
    r.add_argument("--treatment", required=True)
    r.add_argument("--out", required=True, help="window-level results TSV")
    r.add_argument("--gene-out", help="optional gene-level (ACAT) results TSV")
    r.add_argument("--diagnostics", help="JSON with fitted hyper-parameters (default: <out>.diagnostics.json)")
    r.add_argument("--window-col", default="window_id")
    r.add_argument("--gene-col", default="gene_id")
    r.add_argument("--substrate", default="adaptive", choices=["adaptive", "gene", "window", "none"],
                   help="substrate (input) resolution; 'none' tests the IP signal alone")
    r.add_argument("--ip-norm", default="mor", choices=["mor", "background"])
    r.add_argument("--min-ip-count", type=int, default=10)
    r.add_argument("--alpha", type=float, default=0.1, help="FDR target used by independent filtering")
    r.add_argument("--no-independent-filtering", action="store_true")
    r.add_argument("--batch-col", help="sample-sheet column with a batch factor")
    r.add_argument("--prior-level", default="gene", choices=["gene", "window"],
                   help="substrate heterogeneity prior: per gene (hierarchical, default) or per window")
    r.add_argument("--eb-method", default="marginal", choices=["marginal", "deseq2"])
    r.add_argument("--calibrate-usage", action="store_true",
                   help="estimate a variance calibration factor for the usage model")
    r.add_argument("--pair-covariance", dest="pair_covariance", action="store_true", default=False,
                   help="subtract the lysate-shared IP/input covariance when IP and input are paired by condition + "
                        "'replicate' (off by default: more power in simulation, but false calls in a real-count null)")
    r.add_argument("--no-pair-covariance", dest="pair_covariance", action="store_false",
                   help="treat IP and input as independent (the default; kept for backwards compatibility)")
    r.add_argument("--substrate-inference", default="robust", choices=["robust", "posterior"],
                   help="robust: robust empirical-Bayes p-values that stay valid under shrinkage bias of the "
                        "substrate estimate (default); posterior: plug-in posterior mean/variance (v0.1 behaviour, "
                        "anti-conservative in simulation)")
    r.add_argument("--reference", default="t", choices=["t", "normal"],
                   help="t: Student-t reference with Satterthwaite df from the dispersion prior + residual df "
                        "(default); normal: treat estimated dispersions as known")
    r.set_defaults(func=_cmd_run)

    c = sub.add_parser("shift-check", help="input-only diagnostic: how often do features/windows change their "
                       "share of input between conditions? (run before choosing an input resolution)")
    c.add_argument("--counts", required=True, help="window counts TSV (same format as 'run'); needs a feature column")
    c.add_argument("--samples", required=True, help="sample sheet (sample, condition, assay); only IN rows are used")
    c.add_argument("--control", required=True)
    c.add_argument("--treatment", required=True)
    c.add_argument("--outdir", required=True)
    c.add_argument("--window-col", default="window_id")
    c.add_argument("--gene-col", default="gene_id")
    c.add_argument("--feature-col", default="feature_id", help="exon/intron id of each window")
    c.add_argument("--block-col", help="sample-sheet column pairing control and treatment inputs (e.g. RBP)")
    c.set_defaults(func=_cmd_shift_check)

    s = sub.add_parser("simulate", help="simulate a differential eCLIP dataset with known truth")
    s.add_argument("--outdir", required=True)
    s.add_argument("--seed", type=int, default=0)
    s.add_argument("--set", nargs="*", metavar="KEY=VALUE", help="override SimParams fields")
    s.set_defaults(func=_cmd_simulate)
    return ap


def main(argv: list[str] | None = None) -> int:
    a = build_parser().parse_args(argv)
    return a.func(a)


if __name__ == "__main__":
    raise SystemExit(main())
