#!/usr/bin/env python3
"""Figure 2A: shift-check validation on simulated input at real PUF60 depths.

usage: python3 fig2a_validation.py COUNTS WINDOWS RSCRIPT WORKDIR OUT.tsv
  COUNTS    puf60_window_counts_min20.tsv.gz (GSE280899 window counts; windows with >= 20 reads over 26 libraries)
  WINDOWS   windows.tsv.gz (window -> feature annotation)
  RSCRIPT   Rscript with edgeR, for benchmark/semisyn/shift_fit.R
  WORKDIR   scratch folder for the edgeR inputs and fits

The four MDA-MB-436 and SUM149 input libraries (2 vs 2) give each part's real depth (part + complement) and pooled
share. Parts: an exon or intron against the rest of its gene (part >= 20, rest >= 20 reads), and a window against the
rest of its exon or intron (window >= 10, rest >= 20). Simulated log2 share = pooled share + theta * condition +
replicate noise N(0, 0.3^2); theta = 0 ("No shifts") or, for 10% of parts, N(0, 2^2) ("Shifted"); counts are binomial
at the real depth. Each set is scored by shift-check and by an edgeR quasi-likelihood interaction estimator
(SE = |log2FC| / sqrt(F)) deconvolved the same way. Output: % of parts with |theta| > 1 (truth) and each estimate."""
import os, subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from clipdart.shiftcheck import share_shift, GRID, deconvolve  # noqa: E402

COUNTS, WIN, RS, W, OUT = sys.argv[1:6]
os.makedirs(W, exist_ok=True)
LIBS = ["SRR31195374", "SRR31195372", "SRR31195370", "SRR31195368"]
trt = np.array([0, 0, 1, 1])
C = pd.read_csv(COUNTS, sep="\t", index_col=0, usecols=["window_id"] + LIBS)
keep = set(C.index)
fid = pd.concat(ch[ch.window_id.isin(keep)] for ch in pd.read_csv(WIN, sep="\t", usecols=["window_id", "feature_id"],
                chunksize=2_000_000)).set_index("window_id").feature_id.reindex(C.index)
gene = C.index.str.rsplit(":", n=1).str[0]
fe = C.groupby(fid.values).sum(); ge = C.groupby(gene.values).sum()
restf = ge.reindex(fe.index.str.split(":").str[0]).to_numpy() - fe.to_numpy()
okf = (fe.sum(axis=1).to_numpy() >= 20) & (restf.sum(1) >= 20) & (restf >= 0).all(1)
restw = fe.reindex(fid.values).to_numpy() - C.to_numpy()
okw = (C.sum(axis=1).to_numpy() >= 10) & (restw.sum(1) >= 20) & (restw >= 0).all(1)
PARTS = {"feature": (fe.to_numpy()[okf], restf[okf]), "window": (C.to_numpy()[okw], restw[okw])}


def simulate(A, B, frac, seed):
    rng = np.random.default_rng(seed)
    n = A + B; p0 = (A.sum(1) + 0.5) / (n.sum(1) + 1.0)
    theta = np.where(rng.random(len(A)) < frac, rng.normal(0, 2, len(A)), 0.0)
    eps = rng.normal(0, 0.3, A.shape)
    lo = np.log(p0 / (1 - p0))[:, None] + np.log(2) * (theta[:, None] * trt[None, :] + eps)
    a = rng.binomial(n.astype(np.int64), 1 / (1 + np.exp(-lo)))
    return a, n - a, theta


def frac_gt1(w):
    return float(sum(wk * 2 * norm.sf(1 / t) for wk, t in zip(w, GRID) if t > 0))


def edger_frac(a, b, d, lv):
    os.makedirs(d, exist_ok=True)
    M = pd.DataFrame(np.c_[a, b], columns=[l + "|a" for l in LIBS] + [l + "|b" for l in LIBS])
    M.index = [f"p{i}" for i in range(len(M))]; M.to_csv(f"{d}/{lv}.tsv.gz", sep="\t")
    pd.DataFrame({"lib": LIBS, "arm": np.where(trt == 1, "trt", "ctrl")}).to_csv(f"{d}/libs.tsv", sep="\t", index=False)
    subprocess.run([RS, str(ROOT / "benchmark/semisyn/shift_fit.R"), d, lv], check=True)
    r = pd.read_csv(f"{d}/{lv}_fit.tsv", sep="\t"); r = r[np.isfinite(r.logFC) & (r.F > 1e-6)]
    se = np.abs(r.logFC.to_numpy()) / np.sqrt(r.F.to_numpy()); bb = r.logFC.to_numpy()
    ok = np.isfinite(se) & (se > 0) & (se < 5)
    return frac_gt1(deconvolve(bb[ok], se[ok]))


rows = []
for scen, frac in [("No shifts", 0.0), ("Shifted", 0.10)]:
    for lv, (A, B) in PARTS.items():
        a, b, th = simulate(A, B, frac, seed=11 if lv == "feature" else 12)
        rows.append(dict(scenario=scen, level=lv, n=len(a), truth=float((np.abs(th) > 1).mean()),
                         shift_check=share_shift(a, b, trt, level=lv).summary()["frac_abs_gt_1"],
                         edger_based=edger_frac(a, b, f"{W}/{scen.replace(' ', '_')}_{lv}", lv)))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(OUT, sep="\t", index=False)
