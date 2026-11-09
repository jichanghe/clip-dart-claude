"""Adaptive-resolution estimation of the substrate (input) fold-change.

All quantities are log2 fold-changes (treatment / control) in the input
(size-matched input, SMI) libraries.

Decomposition.  For window w of gene g let -w denote the rest of the gene
(gene minus the window).  The window's substrate change is

    theta_w = beta_-w + u_w

beta_-w : fold-change of the rest of the gene ("gene-level" substrate)
u_w     : change in the window's *share* of its gene between conditions
          (isoform switching, alternative polyadenylation, intron retention;
          the quantity tested by differential exon usage methods)

Both pieces are estimated from the input libraries only:

* b_-w, s_g^2  from an NB GLM on the rest-of-gene counts (dispersion
  borrowed from the gene-level fit);
* d_w, s_d^2   from a DEXSeq-style NB GLM on the stacked (window, rest-of-gene)
  counts with one coefficient per library, so the lysate effect shared by
  the window and its gene cancels exactly and the remaining replicate
  dispersion of the window share is estimated directly (with the same
  empirical-Bayes shrinkage as every other arm).

Prior.  u_w ~ sum_k w_k N(0, tau_k^2) on a fixed grid of variances (adaptive
shrinkage, Stephens 2017), weights by marginal ML (EM) over all windows from
d_w ~ sum_k w_k N(0, tau_k^2 + s_d^2).

Posterior (component k, B_k = tau_k^2 / (tau_k^2 + s_d^2)):

    E[theta_w] = b_-w + B_k d_w,      Var = s_g^2 + B_k s_d^2

mixed over components with their posterior probabilities.  tau -> 0 gives the
gene-level input (Flipper "INg"); tau -> inf gives b_-w + d_w, i.e. the
window-level input.  An optional calibration factor kappa (default fixed at
1) scales s_d^2 and can be estimated jointly with the prior.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

_LOG2PI = float(np.log(2 * np.pi))


@dataclass
class MixturePrior:
    """Scale-mixture prior for u_w: sum_k w_k N(0, tau2_k)."""
    weights: np.ndarray
    tau2: np.ndarray
    kappa: float = 1.0
    loglik: float = float("nan")
    n_used: int = 0
    null_loglik: float = float("nan")

    @property
    def pi0(self) -> float:            # mass at (numerically) zero shift
        return float(self.weights[self.tau2 <= 1e-8].sum())

    def to_dict(self) -> dict:
        return {"tau2_grid": [float(t) for t in self.tau2], "weights": [float(w) for w in self.weights],
                "pi_null": self.pi0, "prior_var_u": float(np.sum(self.weights * self.tau2)),
                "kappa": float(self.kappa), "loglik": float(self.loglik), "n_used": int(self.n_used),
                "null_loglik": float(self.null_loglik)}

    @staticmethod
    def point_mass() -> "MixturePrior":
        return MixturePrior(np.array([1.0]), np.array([0.0]))


DEFAULT_TAU2_GRID = np.array([0.0] + [0.01 * 2.0 ** k for k in range(0, 13)])   # 0, 0.01 .. 40.96 log2^2


def fit_mixture_prior(d: np.ndarray, s2: np.ndarray, tau2_grid: np.ndarray | None = None,
                      calibrate: bool = False, kappa_grid=None, max_iter: int = 2000,
                      tol: float = 1e-8) -> MixturePrior:
    """Adaptive-shrinkage (ash-style) prior: mixture weights on a fixed grid of
    variances, estimated by EM to maximise sum_w log sum_k w_k N(d_w; 0, tau2_k + s2_w).
    The problem is convex in the weights, so EM finds the global optimum.
    With ``calibrate=True`` a variance scale kappa for s2 is chosen on a grid
    by profile likelihood."""
    ok = np.isfinite(d) & np.isfinite(s2) & (s2 > 0)
    if ok.sum() < 30:
        raise ValueError("too few windows with usage estimates to fit the substrate prior")
    d, s2 = d[ok], s2[ok]
    grid = DEFAULT_TAU2_GRID if tau2_grid is None else np.asarray(tau2_grid, float)
    kgrid = [1.0] if not calibrate else (kappa_grid if kappa_grid is not None
                                         else np.exp(np.linspace(np.log(0.25), np.log(4.0), 25)))
    best = None
    for kap in kgrid:
        V = grid[None, :] + kap * s2[:, None]
        L = -0.5 * (_LOG2PI + np.log(V) + d[:, None] ** 2 / V)          # (n, K) log-lik
        Lm = L.max(axis=1, keepdims=True)
        E = np.exp(L - Lm)
        w = np.full(grid.size, 1.0 / grid.size)
        ll_old = -np.inf
        for _ in range(max_iter):
            num = E * w
            den = num.sum(axis=1, keepdims=True)
            ll = float(np.sum(np.log(den[:, 0]) + Lm[:, 0]))
            w = (num / den).mean(axis=0)
            if ll - ll_old < tol * (abs(ll) + 1):
                break
            ll_old = ll
        if best is None or ll > best[0]:
            best = (ll, w, kap)
    ll, w, kap = best
    null_ll = float(-0.5 * (_LOG2PI + np.log(kap * s2) + d ** 2 / (kap * s2)).sum())
    w = np.where(w < 1e-10, 0.0, w)
    w /= w.sum()
    return MixturePrior(w, grid.copy(), float(kap), float(ll), int(ok.sum()), null_ll)


def fit_gene_mixture_prior(d: np.ndarray, s2: np.ndarray, gene: np.ndarray,
                           tau2_grid: np.ndarray | None = None, max_iter: int = 5000,
                           tol: float = 1e-9):
    """Hierarchical (gene-level) adaptive-shrinkage prior.

    u_w | gene g ~ N(0, T_g),  T_g ~ sum_k w_k delta(tau2_k).

    Window-specific substrate shifts arise from gene-level events (isoform
    switching, APA) that move a block of windows together, so the
    heterogeneity variance is a property of the gene.  Gene likelihoods
    L_gk = prod_{w in g} N(d_w; 0, tau2_k + s2_w) pool every window of the
    gene; the grid weights are fitted across genes by EM (convex).  Returns
    the prior and the (n_windows, K) posterior gene-component probabilities.
    """
    grid = DEFAULT_TAU2_GRID if tau2_grid is None else np.asarray(tau2_grid, float)
    ok = np.isfinite(d) & np.isfinite(s2) & (s2 > 0)
    if ok.sum() < 30:
        raise ValueError("too few windows with usage estimates to fit the substrate prior")
    codes, gi = np.unique(np.asarray(gene)[ok], return_inverse=True)
    V = grid[None, :] + s2[ok][:, None]
    Lw = -0.5 * (_LOG2PI + np.log(V) + d[ok][:, None] ** 2 / V)
    Lg = np.zeros((codes.size, grid.size))
    np.add.at(Lg, gi, Lw)
    Lm = Lg.max(axis=1, keepdims=True)
    E = np.exp(Lg - Lm)
    w = np.full(grid.size, 1.0 / grid.size)
    ll_old = -np.inf
    for _ in range(max_iter):
        num = E * w
        den = num.sum(axis=1, keepdims=True)
        ll = float(np.sum(np.log(den[:, 0]) + Lm[:, 0]))
        w = (num / den).mean(axis=0)
        if ll - ll_old < tol * (abs(ll) + 1):
            break
        ll_old = ll
    w = np.where(w < 1e-10, 0.0, w)
    w /= w.sum()
    post_g = (E * w) / (E * w).sum(axis=1, keepdims=True)
    # map gene posteriors back to every window (windows of genes without any
    # usable usage estimate get the prior weights)
    gene = np.asarray(gene)
    lookup = {g: i for i, g in enumerate(codes)}
    R = np.tile(w, (gene.size, 1))
    idx = np.array([lookup.get(g, -1) for g in gene])
    R[idx >= 0] = post_g[idx[idx >= 0]]
    null_ll = float(Lw[:, 0].sum()) if grid[0] == 0 else float("nan")
    prior = MixturePrior(w, grid.copy(), 1.0, ll, int(ok.sum()), null_ll)
    return prior, R


def posterior_substrate(b_g, s2_g, d, s2_d, prior: MixturePrior,
                        b_w=None, s2_w=None, component_probs: np.ndarray | None = None):
    """Posterior mean / variance of theta_w.

    Returns (mean, var, p_gene, weight) where p_gene is the posterior
    probability of the small-tau component and weight = E[B] is the share of
    the window-specific deviation that is retained (0 = pure gene-level,
    1 = pure window-level).  If ``component_probs`` (n, K) is given (gene-level
    posterior from :func:`fit_gene_mixture_prior`) it replaces the
    window-only component probabilities.  Windows lacking a rest-of-gene estimate (e.g.
    single-window genes) fall back to the window-level estimate ``b_w``.
    """
    b_g = np.asarray(b_g, float)
    d = np.asarray(d, float)
    has_g = np.isfinite(b_g) & np.isfinite(s2_g)
    has_d = np.isfinite(d) & np.isfinite(s2_d) & (np.asarray(s2_d) > 0)
    sg = np.where(has_g, s2_g, 1.0)
    sd = np.where(has_d, s2_d, 1.0) * prior.kappa
    dd = np.where(has_d, d, 0.0)
    bg = np.where(has_g, b_g, 0.0)
    means, vars_, logw, Bs = [], [], [], []
    for kk, (pk, tk) in enumerate(zip(prior.weights, prior.tau2)):
        if pk <= 0:
            continue
        B = np.where(has_d, tk / (tk + sd), 0.0)
        mk = bg + B * dd
        # without a usable d_w the window inherits the prior variance of u_w
        vk = sg + np.where(has_d, B * sd, tk)
        lk = np.where(has_d, -0.5 * (np.log(tk + sd) + dd ** 2 / (tk + sd)), 0.0)
        means.append(mk)
        vars_.append(vk)
        Bs.append(B)
        logw.append(np.log(pk) + lk if component_probs is None
                    else np.log(np.maximum(component_probs[:, kk], 1e-300)))
    lw = np.vstack(logw)
    lw -= lw.max(axis=0)
    w = np.exp(lw)
    w /= w.sum(axis=0)
    M, V, Bm = np.vstack(means), np.vstack(vars_), np.vstack(Bs)
    mean = (w * M).sum(axis=0)
    var = (w * V).sum(axis=0) + (w * (M - mean) ** 2).sum(axis=0)
    weight = np.where(has_d, (w * Bm).sum(axis=0), 0.0)
    active_tau2 = np.array([tk for pk, tk in zip(prior.weights, prior.tau2) if pk > 0])
    null_rows = active_tau2 <= 1e-8
    p_gene = np.where(has_d, w[null_rows].sum(axis=0) if null_rows.any() else 0.0, np.nan)
    if b_w is not None:
        b_w = np.asarray(b_w, float)
        has_w = np.isfinite(b_w) & np.isfinite(s2_w)
        fb = ~has_g & has_w
        mean = np.where(fb, b_w, mean)
        var = np.where(fb, s2_w, var)
        weight = np.where(fb, 1.0, weight)
        none = ~has_g & ~has_w
    else:
        none = ~has_g
    mean = np.where(none, np.nan, mean)
    var = np.where(none, np.nan, var)
    weight = np.where(none, np.nan, weight)
    return mean, var, p_gene, weight


def robust_eb_pvalue(chi: np.ndarray, m2: np.ndarray, n_grid: int = 120, df: np.ndarray | None = None) -> np.ndarray:
    """Robust empirical-Bayes p-value (Armstrong, Kolesar & Plagborg-Moller 2022).

    The test statistic is z = (delta_hat) / sigma where delta_hat carries a
    shrinkage bias b = t * sigma of unknown size.  Only the second moment
    E[t^2] = m2 is known (from the fitted substrate prior).  The p-value is the
    worst-case rejection probability at |z| = chi over all distributions of t
    with that second moment:

        rho(m2, chi) = sup_{t >= sqrt(m2)} (1 - m2/t^2) r(0, chi) + (m2/t^2) r(t, chi),
        r(t, chi)    = Phi(-chi - t) + Phi(-chi + t).

    m2 = 0 gives the ordinary two-sided normal p-value.  With ``df`` the
    standard normal is replaced by Student's t with those (per-row) degrees of
    freedom, shifted by t (a location-shift approximation).
    """
    from scipy.special import ndtr as _ndtr, stdtr
    chi = np.abs(np.asarray(chi, float))
    dfa = None if df is None else np.broadcast_to(np.asarray(df, float), chi.shape)
    m2 = np.maximum(np.asarray(m2, float), 0.0)
    out = np.full(chi.shape, np.nan)
    ok = np.isfinite(chi) & np.isfinite(m2)
    c, m = chi[ok], m2[ok]
    if dfa is None:
        ndtr = _ndtr
        r0 = 2 * ndtr(-c)
    else:
        dd = np.minimum(dfa[ok], 1e6)
        r0 = 2 * stdtr(dd, -c)
    t0 = np.sqrt(m)
    if dfa is None:
        best = ndtr(-c - t0) + ndtr(-c + t0)        # point mass at t0 (feasible always)
    else:
        best = stdtr(dd, -c - t0) + stdtr(dd, -c + t0)
    # two-point distributions {0, t} with P(t) = m2 / t^2, t > t0; the optimum
    # lies below chi + 8, so search t0 + [0, chi + 8] on a per-row grid
    g = np.linspace(0.0, 1.0, n_grid)[1:]
    step = 20000
    for s in range(0, c.size, step):
        cc, mm, tt, rr = c[s:s + step, None], m[s:s + step, None], t0[s:s + step, None], r0[s:s + step, None]
        t = tt + g[None, :] * (cc + 8.0)
        q = mm / t ** 2
        if dfa is None:
            tail = ndtr(-cc - t) + ndtr(-cc + t)
        else:
            dk = dd[s:s + step, None]
            tail = stdtr(dk, -cc - t) + stdtr(dk, -cc + t)
        val = (1 - q) * rr + q * tail
        best[s:s + step] = np.maximum(best[s:s + step], val.max(axis=1))
    out[ok] = np.minimum(best, 1.0)
    return out
