"""Shared lysate-level variance between libraries ('omega^2').

eCLIP IP and size-matched-input (SMI) libraries of one replicate are prepared
from the same lysate, and all windows of a gene share that lysate's
expression fluctuation.  Count GLMs fitted per library treat these as
independent; the shared part then (i) inflates the variance attributed to a
contrast that actually cancels it and (ii) masks genuine within-gene
substrate heterogeneity.

Model: counts of feature A in library j have mean s_j * mu_A * exp(eps_j + e_Aj)
where eps_j (variance omega^2, natural-log scale) is shared by A and B and
e_Aj, e_Bj and the sampling noise are independent.

Estimator ("proportion cross-moment").  Within one condition with libraries
j = 1..n, let N_A = sum_j y_Aj and pi_j = s_j / sum_k s_k.  Conditional on
N_A the counts are (Dirichlet-)multinomial with mean proportions
proportional to s_j exp(eps_j + e_Aj), so with r_Aj = (y_Aj / N_A - pi_j) / pi_j

    E[ sum_j pi_j r_Aj r_Bj ]  ~=  omega^2 (1 - sum_j pi_j^2)

to first order in eps, because every source of noise that is independent
between A and B (Poisson, Gamma, e_A, e_B) drops out of the cross-moment.
Unlike log-scale residual covariances this does not shrink towards zero at
low counts.  Estimates from all conditions are pooled.
"""
from __future__ import annotations

import numpy as np

LN2_SQ = float(np.log(2.0) ** 2)


def estimate_omega2(YA: np.ndarray, sfA: np.ndarray, YB: np.ndarray, sfB: np.ndarray,
                    groups: np.ndarray, min_total: int = 5, winsor: float = 0.005,
                    n_boot: int = 200, seed: int = 0) -> dict:
    """Shared variance of A and B (columns aligned by lysate), in log2^2 units.

    ``groups`` labels the libraries' condition; only groups with >= 2
    libraries contribute.  Rows need >= ``min_total`` reads in both A and B
    within a group.
    """
    YA = np.asarray(YA, float)
    YB = np.asarray(YB, float)
    groups = np.asarray(groups)
    stats, denoms = [], []
    for g in np.unique(groups):
        cols = np.where(groups == g)[0]
        if cols.size < 2:
            continue
        a, b = YA[:, cols], YB[:, cols]
        NA, NB = a.sum(1), b.sum(1)
        sel = (NA >= min_total) & (NB >= min_total)
        if sel.sum() == 0:
            continue
        piA = sfA[cols] / sfA[cols].sum()
        piB = sfB[cols] / sfB[cols].sum()
        pi = np.sqrt(piA * piB)
        pi = pi / pi.sum()
        rA = (a[sel] / NA[sel, None] - piA) / piA
        rB = (b[sel] / NB[sel, None] - piB) / piB
        stats.append((pi * rA * rB).sum(1))
        denoms.append(np.full(sel.sum(), 1.0 - np.sum(pi ** 2)))
    if not stats:
        return {"omega2": 0.0, "omega2_raw": 0.0, "se": float("nan"), "n_used": 0,
                "note": "no condition with >=2 libraries and enough reads; set to 0"}
    s = np.concatenate(stats)
    den = np.concatenate(denoms)
    lo, hi = np.quantile(s, [winsor, 1 - winsor])
    s = np.clip(s, lo, hi)
    est_nat = float(np.sum(s) / np.sum(den))
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        i = rng.integers(0, s.size, s.size)
        boots.append(np.sum(s[i]) / np.sum(den[i]))
    se = float(np.std(boots)) / LN2_SQ
    raw = est_nat / LN2_SQ
    return {"omega2": max(raw, 0.0), "omega2_raw": raw, "se": se, "n_used": int(s.size)}


def contrast_weight(X: np.ndarray, coef: int = 1) -> float:
    """sum_j h_j^2 for the OLS weights h of coefficient ``coef`` (e.g.
    1/n_t + 1/n_c for a two-group design): converts a per-library shared
    variance into the covariance of two fold-change estimates."""
    h = np.linalg.pinv(X)[coef]
    return float(np.sum(h ** 2))


def omega2_by_level(YA: np.ndarray, sfA: np.ndarray, YB: np.ndarray, sfB: np.ndarray,
                    groups: np.ndarray, n_bins: int = 5, min_rows: int = 200) -> tuple[np.ndarray, dict]:
    """Depth-binned shared variance.  Rows are binned by min(total A, total B)
    and omega^2 is estimated within each bin (floored at 0); every row gets
    its bin's value.  On real eCLIP data the shared component grows with
    depth, so a single pooled value would over-correct sparse windows."""
    depth = np.minimum(np.asarray(YA).sum(1), np.asarray(YB).sum(1))
    out = np.zeros(depth.size)
    ok = depth >= 2
    if ok.sum() < min_rows:
        return out, {"bins": [], "note": "too few rows; omega2 = 0"}
    nb = int(max(1, min(n_bins, ok.sum() // min_rows)))
    edges = np.quantile(depth[ok], np.linspace(0, 1, nb + 1))
    edges[0], edges[-1] = -np.inf, np.inf
    info = []
    for b in range(nb):
        sel = (depth > edges[b]) & (depth <= edges[b + 1]) if b else (depth <= edges[1])
        est = estimate_omega2(YA[sel], sfA, YB[sel], sfB, groups, min_total=1, n_boot=50)
        out[sel] = est["omega2"]
        info.append({"depth_upper": float(edges[b + 1]), "n": int(sel.sum()),
                     "omega2": est["omega2"], "se": est["se"]})
    return out, {"bins": info}
