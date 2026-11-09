"""Input-only diagnostic: how often does a feature's or window's share of input change between conditions?

For every part (a feature against the rest of its gene, or a window against the rest of its feature) the
log2 share ratio y = log2((a+0.5)/(b+0.5)) is computed per input library and modelled by weighted least
squares, y = block/intercept + theta * treatment, with variance = binomial term + an extra-binomial
variance sigma^2 that is estimated per count bin by the Paule-Mandel moment equation.  No IP counts are
used.  The estimates are then deconvolved into a normal scale mixture
    theta ~ pi0 * delta_0 + sum_k pi_k N(0, tau_k^2)
by EM, giving the expected fraction of parts whose share changes by more than 2^c-fold.

The semi-synthetic benchmark in the manuscript shows why this matters: with 1% of features and windows
shifted, gene- and feature-level input normalisation already gave FDP 0.13-0.26 at a 0.10 target.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.stats import norm

LN2 = np.log(2.0)
GRID = np.r_[0.0, 0.1 * 2.0 ** np.arange(0, 7)]  # tau grid (log2): 0, 0.1 ... 6.4


@dataclass
class ShiftResult:
    level: str
    table: pd.DataFrame            # per-part estimates
    weights: np.ndarray            # mixture weights on GRID
    sigma2: list = field(default_factory=list)

    def summary(self) -> dict:
        w = self.weights
        out = dict(level=self.level, n=int(len(self.table)), pi0=float(w[0]),
                   n_fdr10=int((self.table.padj < 0.1).sum()))
        for c in (0.5, 1.0, 2.0):
            out[f"frac_abs_gt_{c:g}"] = float(sum(wk * 2 * norm.sf(c / t) for wk, t in zip(w, GRID) if t > 0))
        out["median_se"] = float(self.table.se.median())
        return out


def _design(trt: np.ndarray, block: np.ndarray | None) -> np.ndarray:
    if block is None:
        return np.column_stack([np.ones(trt.size), trt])
    codes, idx = np.unique(block, return_inverse=True)
    D = np.zeros((trt.size, codes.size))
    D[np.arange(trt.size), idx] = 1.0
    return np.column_stack([D, trt])


def _wls(y: np.ndarray, w: np.ndarray, X: np.ndarray, chunk: int = 20000):
    """Per-row weighted least squares with a shared design. Returns beta_trt, its variance, weighted RSS."""
    U, p = y.shape[0], X.shape[1]
    beta = np.empty(U); var = np.empty(U); rss = np.empty(U)
    for s in range(0, U, chunk):
        yy, ww = y[s:s + chunk], w[s:s + chunk]
        XtWX = np.einsum("un,np,nq->upq", ww, X, X)
        XtWy = np.einsum("un,np,un->up", ww, X, yy)
        XtWX += np.eye(p)[None] * 1e-10
        inv = np.linalg.inv(XtWX)
        b = np.einsum("upq,uq->up", inv, XtWy)
        r = yy - b @ X.T
        beta[s:s + chunk] = b[:, -1]
        var[s:s + chunk] = inv[:, -1, -1]
        rss[s:s + chunk] = (ww * r * r).sum(1)
    return beta, var, rss


def _paule_mandel(y, v, X, max_units=20000, seed=0) -> float:
    """sigma^2 >= 0 such that the mean weighted RSS per residual df equals 1."""
    n, p = X.shape
    if n - p <= 0:
        raise ValueError("no residual degrees of freedom: need more input libraries than design columns")
    if y.shape[0] > max_units:
        sel = np.random.default_rng(seed).choice(y.shape[0], max_units, replace=False)
        y, v = y[sel], v[sel]

    def f(s2):
        _, _, rss = _wls(y, 1.0 / (v + s2), X)
        return rss.mean() / (n - p) - 1.0

    if f(0.0) <= 0:
        return 0.0
    lo, hi = 0.0, 1.0
    while f(hi) > 0 and hi < 1e3:
        hi *= 4
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return 0.5 * (lo + hi)


def deconvolve(beta: np.ndarray, se: np.ndarray, iters: int = 1000) -> np.ndarray:
    ok = np.isfinite(beta) & np.isfinite(se) & (se > 0)
    b, s = beta[ok], se[ok]
    L = norm.pdf(b[:, None], 0.0, np.sqrt(GRID[None, :] ** 2 + s[:, None] ** 2))
    w = np.full(GRID.size, 1.0 / GRID.size)
    for _ in range(iters):
        P = L * w
        P /= P.sum(1, keepdims=True)
        w_new = P.mean(0)
        if np.abs(w_new - w).max() < 1e-8:
            return w_new
        w = w_new
    return w


def share_shift(A: np.ndarray, B: np.ndarray, trt: np.ndarray, block: np.ndarray | None = None,
                ids=None, level: str = "part", n_bins: int = 10) -> ShiftResult:
    """A, B: parts x libraries counts of the part and of its complement. trt: 0/1 per library."""
    A = np.asarray(A, float); B = np.asarray(B, float); trt = np.asarray(trt, float)
    y = np.log2((A + 0.5) / (B + 0.5))
    v = (1.0 / (A + 0.5) + 1.0 / (B + 0.5)) / LN2 ** 2
    X = _design(trt, block)
    depth = np.log1p(A).mean(1)
    edges = np.unique(np.quantile(depth, np.linspace(0, 1, n_bins + 1)))
    bins = np.clip(np.searchsorted(edges, depth, side="right") - 1, 0, max(edges.size - 2, 0))
    beta = np.empty(len(y)); var = np.empty(len(y)); s2s = []
    for k in np.unique(bins):
        m = bins == k
        s2 = _paule_mandel(y[m], v[m], X)
        s2s.append(float(s2))
        b, vv, _ = _wls(y[m], 1.0 / (v[m] + s2), X)
        beta[m], var[m] = b, vv
    se = np.sqrt(var)
    p = 2 * norm.sf(np.abs(beta / se))
    from .model import bh  # local import keeps module load light
    tab = pd.DataFrame({"id": ids if ids is not None else np.arange(len(y)), "log2_share_change": beta,
                        "se": se, "pvalue": p, "padj": bh(p)})
    return ShiftResult(level=level, table=tab, weights=deconvolve(beta, se), sigma2=s2s)


def parts_from_windows(counts: pd.DataFrame, libs: list[str], window_col: str, feature_col: str, gene_col: str,
                       min_part: int = 20, min_window: int = 10, min_rest: int = 20):
    """Build (feature vs rest of gene) and (window vs rest of feature) count pairs from a window table.
    Rows whose window id starts with 'PSEUDO|' only contribute to totals (they carry untested input)."""
    Y = counts[libs].to_numpy(float)
    fe = counts.groupby(feature_col)[libs].sum()
    ge = counts.groupby(gene_col)[libs].sum()
    g_of_f = counts.drop_duplicates(feature_col).set_index(feature_col)[gene_col].reindex(fe.index)
    restg = ge.reindex(g_of_f.values).to_numpy() - fe.to_numpy()
    okf = (fe.sum(axis=1).to_numpy() >= min_part) & (restg.sum(1) >= min_rest) & (restg >= 0).all(1)
    feat = (fe.index[okf].to_numpy(), fe.to_numpy()[okf], restg[okf])
    real = ~counts[window_col].astype(str).str.startswith("PSEUDO|").to_numpy()
    restf = fe.reindex(counts[feature_col]).to_numpy() - Y
    okw = real & (Y.sum(1) >= min_window) & (restf.sum(1) >= min_rest) & (restf >= 0).all(1)
    win = (counts[window_col].to_numpy()[okw], Y[okw], restf[okw])
    return feat, win


def recommend(window_frac: float, feature_frac: float) -> str:
    worst = max(window_frac, feature_frac)
    if worst < 0.005:
        return ("low: fewer than 0.5% of parts shift >2-fold; gene- or feature-level input normalisation "
                "is unlikely to drive many false calls")
    if worst < 0.02:
        return ("moderate: 0.5-2% of parts shift >2-fold; in the semi-synthetic benchmark 1% already gave "
                "FDP 0.13-0.26 for gene/feature-level input. Prefer window-level input or report both")
    return ("high: >2% of parts shift >2-fold; only window-level input kept FDR in the benchmark. Treat "
            "gene- or feature-level calls as provisional")
