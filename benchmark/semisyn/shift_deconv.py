"""Deconvolve edgeR share-shift estimates: theta ~ pi0*delta0 + sum_k pi_k N(0, tau_k^2); estimate ~ N(theta, se^2).
Reports the expected fraction of units with |theta| > 0.5, 1, 2 (log2).  usage: shift_deconv.py FIT_TSV..."""
import sys, numpy as np, pandas as pd
from scipy.stats import norm
grid = np.r_[0, 0.1 * 2 ** np.arange(0, 7)]          # tau (log2): 0, 0.1 .. 6.4
def fit(b, se, it=500):
    S = np.sqrt(grid[None, :] ** 2 + se[:, None] ** 2); L = norm.pdf(b[:, None], 0, S)
    w = np.full(grid.size, 1 / grid.size)
    for _ in range(it):
        P = L * w; P /= P.sum(1, keepdims=True); w_new = P.mean(0)
        if np.abs(w_new - w).max() < 1e-7: break
        w = w_new
    return w
rows = []; WS = []
for f in sys.argv[1:]:
    r = pd.read_csv(f, sep='\t'); r = r[np.isfinite(r.logFC) & (r.F > 1e-6)]
    se = np.abs(r.logFC.to_numpy()) / np.sqrt(r.F.to_numpy()); b = r.logFC.to_numpy()
    ok = np.isfinite(se) & (se > 0) & (se < 5); b, se = b[ok], se[ok]
    w = fit(b, se); WS.append(w.tolist())
    frac = {f'P(|theta|>{c})': float(sum(wk * 2 * norm.sf(c / t) for wk, t in zip(w, grid) if t > 0)) for c in (0.5, 1, 2)}
    rows.append(dict(fit=f, n=int(ok.sum()), pi0=round(float(w[0]), 3), fdr10=int((r.FDR < 0.1).sum()), **{k: round(v, 4) for k, v in frac.items()},
                     median_se=round(float(np.median(se)), 3)))
print(pd.DataFrame(rows).to_string(index=False))
import json
json.dump({r['fit']: dict(grid=grid.tolist(), w=W) for r, W in zip(rows, WS)}, open('shift/mixtures.json', 'w'), indent=1)
