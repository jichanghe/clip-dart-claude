"""Input share shifts between K562 and HepG2 across ENCODE RBP eCLIP size-matched inputs.

usage: python3 -I encode_shift.py <encode_inputs_slim dir> <outdir>

Analyses (all input-only, with clipdart.shiftcheck):
  pooled      30 K562 vs 30 HepG2 inputs, block = RBP (the average cell-line difference)
  pooled_null 15 vs 15 random K562 RBPs, and the same for HepG2 (no cell-line difference)
  pairs       2-vs-2 designs like a typical differential eCLIP: RBPs (a, b) in K562 vs (a, b) in HepG2,
              15 disjoint random pairs
  pairs_null  2-vs-2 within one line: K562 (a, b) vs K562 (c, d), and the same in HepG2
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "/home/claude/clip-dart-claude/src")
from clipdart.shiftcheck import GRID, share_shift  # noqa: E402

src, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
smp = pd.read_csv(src / "samplesheet.tsv", sep="\t")
LIBS = smp.lib.tolist()
RBPS = sorted(smp.target.unique())
cache = out / "cache.npz"
t0 = time.time()
if cache.exists():
    z = np.load(cache, allow_pickle=True)
    W, wfeat, F, fgene, G = z["W"], z["wfeat"], z["F"], z["fgene"], z["G"]
else:
    dt = {l: np.int32 for l in LIBS}
    w = pd.read_csv(src / "windows_input_counts.tsv.gz", sep="\t", usecols=["window_id", "feature_id"] + LIBS, dtype=dt)
    f = pd.read_csv(src / "input_sums_feature.tsv.gz", sep="\t", index_col=0, dtype=dt)
    g = pd.read_csv(src / "input_sums_gene.tsv.gz", sep="\t", index_col=0, dtype=dt)
    f = f[LIBS]; g = g[LIBS]
    fgene_id = f.index.str.rsplit(":", n=1).str[0]
    fgene = g.index.get_indexer(fgene_id)
    keepf = fgene >= 0
    f, fgene = f[keepf], fgene[keepf]
    wfeat = f.index.get_indexer(w.feature_id)
    keepw = wfeat >= 0
    W = w.loc[keepw, LIBS].to_numpy(np.int32); wfeat = wfeat[keepw]
    F = f.to_numpy(np.int32); G = g.to_numpy(np.int32)
    del w
    np.savez(cache, W=W, wfeat=wfeat, F=F, fgene=fgene, G=G)
print(f"loaded {W.shape[0]:,} windows, {F.shape[0]:,} features, {G.shape[0]:,} genes ({time.time() - t0:.0f} s)", flush=True)
col = {l: i for i, l in enumerate(LIBS)}


def parts(libs, max_windows=None, seed=0, min_part=20, min_window=10, min_rest=20):
    j = np.array([col[l] for l in libs])
    Fs, Gs = F[:, j].astype(np.int64), G[:, j].astype(np.int64)
    restg = Gs[fgene] - Fs
    okf = (Fs.sum(1) >= min_part) & (restg.sum(1) >= min_rest) & (restg >= 0).all(1)
    keep = []
    for s0 in range(0, W.shape[0], 500_000):  # chunked: never copy the whole window matrix
        Wc = W[s0:s0 + 500_000][:, j].astype(np.int64)
        rf = Fs[wfeat[s0:s0 + 500_000]] - Wc
        ok = (Wc.sum(1) >= min_window) & (rf.sum(1) >= min_rest) & (rf >= 0).all(1)
        keep.append(s0 + np.flatnonzero(ok))
    cand = np.concatenate(keep)
    n_win_all = cand.size
    if max_windows and cand.size > max_windows:
        cand = np.sort(np.random.default_rng(seed).choice(cand, max_windows, replace=False))
    Ws = W[cand][:, j].astype(np.int64)
    return (Fs[okf], restg[okf]), (Ws, Fs[wfeat[cand]] - Ws), n_win_all


def run(name, libs, trt, block=None, max_windows=600_000, seed=0):
    (fa, fb), (wa, wb), n_win_all = parts(libs, max_windows, seed)
    res = dict(name=name, libs=list(libs), n_libs=len(libs))
    for level, A, B in (("feature", fa, fb), ("window", wa, wb)):
        r = share_shift(A, B, np.asarray(trt), block=block, level=level)
        s = r.summary()
        if level == "window":
            s["n_tested_before_subsample"] = int(n_win_all)
        res[level] = s | {"weights": r.weights.tolist(), "sigma2": r.sigma2}
    print(f"{name:32s} feat {100 * res['feature']['frac_abs_gt_1']:5.1f}%  win {100 * res['window']['frac_abs_gt_1']:5.1f}%  "
          f"(>1.4x: {100 * res['feature']['frac_abs_gt_0.5']:4.1f}/{100 * res['window']['frac_abs_gt_0.5']:4.1f}%)  "
          f"FDR10 {res['feature']['n_fdr10']}/{res['window']['n_fdr10']}  ({time.time() - t0:.0f} s)", flush=True)
    return res


results = []
rng = np.random.default_rng(2026)
K = [f"{r}_K562" for r in RBPS]; H = [f"{r}_HepG2" for r in RBPS]
which = sys.argv[3] if len(sys.argv) > 3 else "all"

if which in ("all", "pooled"):
    results.append(run("pooled_K562_vs_HepG2", K + H, [0] * 30 + [1] * 30, block=np.array(RBPS + RBPS)))
    for line, L in (("K562", K), ("HepG2", H)):
        p = rng.permutation(30)
        results.append(run(f"pooled_null_{line}", [L[i] for i in p], [0] * 15 + [1] * 15))
if which in ("all", "pairs"):
    p = np.random.default_rng(7).permutation(30)
    for k in range(15):
        a, b = RBPS[p[2 * k]], RBPS[p[2 * k + 1]]
        results.append(run(f"pair_{a}+{b}", [f"{a}_K562", f"{b}_K562", f"{a}_HepG2", f"{b}_HepG2"], [0, 0, 1, 1], seed=k))
    for line in ("K562", "HepG2"):
        p = np.random.default_rng(11 if line == "K562" else 13).permutation(30)
        for k in range(7):
            q = [RBPS[i] for i in p[4 * k:4 * k + 4]]
            results.append(run(f"null_{line}_{q[0]}+{q[1]}_vs_{q[2]}+{q[3]}", [f"{x}_{line}" for x in q], [0, 0, 1, 1], seed=k))

(out / f"encode_shift_{which}.json").write_text(json.dumps(dict(grid=GRID.tolist(), results=results), indent=1))
rows = []
for r in results:
    for lv in ("feature", "window"):
        s = r[lv]
        rows.append(dict(name=r["name"], level=lv, n=s["n"], pi0=s["pi0"], n_fdr10=s["n_fdr10"],
                         gt05=s["frac_abs_gt_0.5"], gt1=s["frac_abs_gt_1"], gt2=s["frac_abs_gt_2"], median_se=s["median_se"]))
pd.DataFrame(rows).to_csv(out / f"encode_shift_{which}.tsv", sep="\t", index=False)
print("DONE", which)
