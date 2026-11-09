"""Vectorised negative-binomial GLM machinery used by CLIP-DART.

Everything here operates on a whole count matrix at once (rows = windows or
genes, columns = libraries) so that tens of thousands of small GLMs can be fit
in pure NumPy without per-row Python loops.

Conventions
-----------
* ``Y``      : (n, m) non-negative integer counts.
* ``X``      : (m, p) design matrix shared by all rows.
* ``log_off``: (m,) or (n, m) natural-log offsets (log size factors).
* dispersions follow the NB2 parameterisation Var(Y) = mu + alpha * mu**2.
* coefficients are returned on the natural-log scale by the low-level
  functions; :func:`fit_arm` converts the coefficient of interest to log2.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.special import gammaln, polygamma

LN2 = float(np.log(2.0))
MIN_MU = 1e-10
ETA_CLIP = 30.0


# ---------------------------------------------------------------------------
# size factors
# ---------------------------------------------------------------------------
def size_factors_poscounts(Y: np.ndarray, rows: np.ndarray | None = None) -> np.ndarray:
    """Median-of-ratios size factors using the 'poscounts' geometric mean.

    The geometric mean of each row is computed over positive counts only but
    divided by the total number of libraries, which keeps rows containing
    zeros usable (same definition as DESeq2 ``type = "poscounts"``).  The
    factors are rescaled to have geometric mean 1.
    """
    Y = np.asarray(Y, dtype=float)
    if rows is not None:
        Y = Y[rows]
    m = Y.shape[1]
    with np.errstate(divide="ignore"):
        logY = np.where(Y > 0, np.log(np.where(Y > 0, Y, 1.0)), 0.0)
    lgm = logY.sum(axis=1) / m
    ok = (Y > 0).any(axis=1)
    sf = np.empty(m)
    for j in range(m):
        use = ok & (Y[:, j] > 0)
        if use.sum() == 0:
            raise ValueError(f"library {j} has no positive counts in the rows used for normalisation")
        sf[j] = np.exp(np.median(logY[use, j] - lgm[use]))
    return sf / np.exp(np.mean(np.log(sf)))


# ---------------------------------------------------------------------------
# likelihood pieces
# ---------------------------------------------------------------------------
def nb_logpmf(y: np.ndarray, mu: np.ndarray, alpha) -> np.ndarray:
    """Element-wise NB2 log-pmf.  ``alpha`` broadcasts against ``mu``."""
    mu = np.maximum(mu, MIN_MU)
    r = 1.0 / alpha
    return (gammaln(y + r) - gammaln(r) - gammaln(y + 1.0)
            + r * (np.log(r) - np.log(r + mu)) + y * (np.log(mu) - np.log(r + mu)))


def _as_offset(log_off: np.ndarray, n: int, m: int) -> np.ndarray:
    log_off = np.asarray(log_off, dtype=float)
    if log_off.ndim == 1:
        return np.broadcast_to(log_off, (n, m))
    return log_off


def irls_nb(Y: np.ndarray, X: np.ndarray, log_off: np.ndarray, alpha: np.ndarray,
            prior_prec: np.ndarray | None = None, maxit: int = 100, tol: float = 1e-8):
    """Fit one NB GLM per row by penalised IRLS.

    ``prior_prec`` is an optional length-p vector of ridge precisions (natural
    log scale) used only to keep coefficients finite under complete
    separation (e.g. a condition with all-zero counts).  Returns
    ``beta (n,p)``, ``cov (n,p,p)`` (inverse penalised Fisher information),
    ``mu (n,m)`` and a convergence flag per row.
    """
    Y = np.asarray(Y, dtype=float)
    n, m = Y.shape
    p = X.shape[1]
    off = _as_offset(log_off, n, m)
    alpha = np.asarray(alpha, dtype=float).reshape(n, 1)
    lam = np.zeros(p) if prior_prec is None else np.asarray(prior_prec, dtype=float)
    Lam = np.diag(lam)

    q = np.log(Y + 0.5) - off
    beta = np.linalg.lstsq(X, q.T, rcond=None)[0].T
    obj_old = np.full(n, -np.inf)
    conv = np.zeros(n, dtype=bool)
    for _ in range(maxit):
        eta = np.clip(beta @ X.T + off, -ETA_CLIP, ETA_CLIP)
        mu = np.exp(eta)
        w = mu / (1.0 + alpha * mu)
        z = eta - off + (Y - mu) / np.maximum(mu, MIN_MU)
        XtWX = np.einsum("nm,mp,mq->npq", w, X, X) + Lam
        XtWz = np.einsum("nm,mp->np", w * z, X)
        beta_new = np.linalg.solve(XtWX, XtWz[..., None])[..., 0]
        eta_new = np.clip(beta_new @ X.T + off, -ETA_CLIP, ETA_CLIP)
        obj = nb_logpmf(Y, np.exp(eta_new), alpha).sum(axis=1) - 0.5 * (beta_new ** 2 @ lam)
        # step-halving for the (rare) rows whose objective decreased
        bad = obj < obj_old - 1e-10
        if bad.any():
            for _h in range(10):
                beta_new[bad] = 0.5 * (beta_new[bad] + beta[bad])
                eta_b = np.clip(beta_new[bad] @ X.T + off[bad], -ETA_CLIP, ETA_CLIP)
                obj[bad] = nb_logpmf(Y[bad], np.exp(eta_b), alpha[bad]).sum(axis=1) \
                    - 0.5 * (beta_new[bad] ** 2 @ lam)
                bad_idx = np.where(bad)[0]
                still = obj[bad_idx] < obj_old[bad_idx] - 1e-10
                bad[bad_idx[~still]] = False
                if not bad.any():
                    break
        delta = np.abs(obj - obj_old) / (np.abs(obj) + 0.1)
        beta = beta_new
        conv = delta < tol
        obj_old = obj
        if conv.all():
            break
    eta = np.clip(beta @ X.T + off, -ETA_CLIP, ETA_CLIP)
    mu = np.exp(eta)
    w = mu / (1.0 + alpha * mu)
    XtWX = np.einsum("nm,mp,mq->npq", w, X, X) + Lam
    cov = np.linalg.inv(XtWX)
    return beta, cov, mu, conv


def cox_reid_apl_grid(Y: np.ndarray, mu: np.ndarray, X: np.ndarray, log_alpha_grid: np.ndarray) -> np.ndarray:
    """Cox-Reid adjusted profile log-likelihood on a grid of log-dispersions.

    ``mu`` is held fixed (as in DESeq2's dispersion step).  Returns (n, G).
    """
    n, m = Y.shape
    out = np.empty((n, log_alpha_grid.size))
    for k, la in enumerate(log_alpha_grid):
        a = np.exp(la)
        ll = nb_logpmf(Y, mu, a).sum(axis=1)
        w = mu / (1.0 + a * mu)
        XtWX = np.einsum("nm,mp,mq->npq", w, X, X)
        _sign, logdet = np.linalg.slogdet(XtWX)
        out[:, k] = ll - 0.5 * logdet
    return out


def _grid_argmax_refined(obj: np.ndarray, grid: np.ndarray) -> np.ndarray:
    """Arg-max on a grid followed by parabolic refinement through 3 points."""
    idx = np.argmax(obj, axis=1)
    G = grid.size
    res = grid[idx].astype(float)
    inner = (idx > 0) & (idx < G - 1)
    i = idx[inner]
    rows = np.where(inner)[0]
    y0, y1, y2 = obj[rows, i - 1], obj[rows, i], obj[rows, i + 1]
    h = grid[1] - grid[0]
    denom = y0 - 2 * y1 + y2
    with np.errstate(divide="ignore", invalid="ignore"):
        shift = np.where(denom < 0, 0.5 * h * (y0 - y2) / denom, 0.0)
    res[rows] = grid[i] + np.clip(shift, -h, h)
    return res


# ---------------------------------------------------------------------------
# dispersion trend + empirical-Bayes shrinkage
# ---------------------------------------------------------------------------
@dataclass
class DispersionTrend:
    kind: str                      # "parametric" or "local"
    a0: float = float("nan")       # asymptotic dispersion
    a1: float = float("nan")       # extra-Poisson term
    knots_x: np.ndarray | None = None
    knots_y: np.ndarray | None = None

    def __call__(self, mean: np.ndarray) -> np.ndarray:
        mean = np.maximum(np.asarray(mean, dtype=float), 1e-3)
        if self.kind == "parametric":
            return self.a0 + self.a1 / mean
        lx = np.log(mean)
        return np.exp(np.interp(lx, self.knots_x, self.knots_y))

    def to_dict(self) -> dict:
        d = {"kind": self.kind}
        if self.kind == "parametric":
            d.update(a0=self.a0, a1=self.a1)
        else:
            d.update(knots_x=self.knots_x.tolist(), knots_y=self.knots_y.tolist())
        return d


def fit_parametric_trend(mean: np.ndarray, disp: np.ndarray, maxit: int = 20) -> DispersionTrend | None:
    """Gamma-family GLM (identity link) of disp ~ a0 + a1 / mean, with the
    iterative outlier exclusion used by DESeq2's parametric fit."""
    x = 1.0 / mean
    a = np.array([0.1, 1.0])
    use = np.ones(mean.size, dtype=bool)
    for _ in range(maxit):
        fitted = a[0] + a[1] * x
        ratio = disp / fitted
        use = (ratio > 1e-4) & (ratio < 15)
        if use.sum() < 10:
            return None
        A = np.column_stack([np.ones(use.sum()), x[use]])
        b = a.copy()
        for _irls in range(50):
            f = A @ b
            if np.any(f <= 0):
                return None
            W = 1.0 / f ** 2
            b_new = np.linalg.solve(A.T @ (A * W[:, None]), A.T @ (W * disp[use]))
            if np.all(np.abs(b_new - b) <= 1e-8 * (np.abs(b) + 1e-8)):
                b = b_new
                break
            b = b_new
        if np.any(b <= 0):
            return None
        if np.all(np.abs(np.log(b) - np.log(a)) < 1e-6):
            a = b
            break
        a = b
    return DispersionTrend("parametric", a0=float(a[0]), a1=float(a[1]))


def fit_local_trend(mean: np.ndarray, disp: np.ndarray, n_bins: int = 25) -> DispersionTrend:
    """Robust fallback: running median of log-dispersion in log-mean bins."""
    lx = np.log(mean)
    ly = np.log(disp)
    qs = np.quantile(lx, np.linspace(0, 1, n_bins + 1))
    kx, ky = [], []
    for lo, hi in zip(qs[:-1], qs[1:]):
        sel = (lx >= lo) & (lx <= hi)
        if sel.sum() >= 5:
            kx.append(np.median(lx[sel]))
            ky.append(np.median(ly[sel]))
    kx, ky = np.asarray(kx), np.asarray(ky)
    order = np.argsort(kx)
    return DispersionTrend("local", knots_x=kx[order], knots_y=ky[order])


def pooled_binned_trend(base_mean: np.ndarray, apl: np.ndarray, grid: np.ndarray,
                        min_rows: int = 50, max_bins: int = 30) -> tuple[DispersionTrend, dict]:
    """Selection-free mean-dispersion trend.

    Rows are binned by log mean; within each bin the common dispersion that
    maximises the *summed* Cox-Reid likelihood is found (edgeR-style pooled
    estimate, which uses every row including those whose individual
    estimate sits at the boundary).  A parametric curve a0 + a1/mean is then
    fitted to the bin estimates (weighted least squares on the log scale);
    if that fails, the bin estimates are interpolated.
    """
    lm = np.log(np.maximum(base_mean, 1e-3))
    n = lm.size
    n_bins = int(max(1, min(max_bins, n // min_rows)))
    edges = np.quantile(lm, np.linspace(0, 1, n_bins + 1))
    bx, by, bw = [], [], []
    for b in range(n_bins):
        sel = (lm >= edges[b]) & (lm <= edges[b + 1]) if b == n_bins - 1 else (lm >= edges[b]) & (lm < edges[b + 1])
        if sel.sum() < 5:
            continue
        s = apl[sel].sum(axis=0)
        la = _grid_argmax_refined(s[None, :], grid)[0]
        bx.append(np.median(lm[sel]))
        by.append(la)
        bw.append(sel.sum())
    bx, by, bw = np.array(bx), np.array(by), np.array(bw, float)
    info = {"bin_log_mean": bx.tolist(), "bin_log_alpha": by.tolist()}
    interior = by > grid[0] + 1e-9
    trend = None
    if interior.sum() >= 3:
        from scipy.optimize import least_squares
        mu = np.exp(bx[interior])
        tgt = by[interior]
        wt = np.sqrt(bw[interior])

        def res(p):
            return wt * (np.log(p[0] + p[1] / mu) - tgt)
        best = None
        for a0 in (0.01, 0.1, 0.5):
            for a1 in (0.01, 1.0, 5.0):
                r = least_squares(res, x0=[a0, a1], bounds=([1e-8, 0.0], [100.0, 1e4]))
                if best is None or r.cost < best.cost:
                    best = r
        trend = DispersionTrend("parametric", a0=float(best.x[0]), a1=float(best.x[1]))
        # accept the parametric curve only if it tracks the bins reasonably
        resid = np.log(trend(np.exp(bx))) - by
        if np.sqrt(np.average(resid[interior] ** 2, weights=bw[interior])) > 0.5:
            trend = None
    if trend is None:
        # weighted running mean over neighbouring bins (5-bin window)
        ys = np.empty_like(by)
        for i in range(by.size):
            lo, hi = max(0, i - 2), min(by.size, i + 3)
            ys[i] = np.average(by[lo:hi], weights=bw[lo:hi])
        trend = DispersionTrend("local", knots_x=bx, knots_y=ys)
        info["trend_fallback"] = True
    return trend, info


def marginal_prior_var(apl: np.ndarray, grid: np.ndarray, log_trend: np.ndarray,
                       var_grid: np.ndarray | None = None) -> float:
    """Variance of the log-normal dispersion prior chosen by maximising the
    marginal likelihood  sum_w log int exp(APL_w(a)) N(a; trend_w, s^2) da,
    integrated numerically on the dispersion grid."""
    if var_grid is None:
        var_grid = np.exp(np.linspace(np.log(0.01), np.log(8.0), 41))
    h = grid[1] - grid[0]
    A = apl - apl.max(axis=1, keepdims=True)
    best_v, best_ll = None, -np.inf
    for v in var_grid:
        lp = -0.5 * (grid[None, :] - log_trend[:, None]) ** 2 / v - 0.5 * np.log(2 * np.pi * v)
        z = A + lp
        zm = z.max(axis=1, keepdims=True)
        ll = float(np.sum(zm[:, 0] + np.log(np.exp(z - zm).sum(axis=1) * h)))
        if ll > best_ll:
            best_v, best_ll = v, ll
    return float(best_v)


def trigamma_inverse(x: float) -> float:
    """Solve trigamma(y) = x for y > 0 (Newton iteration as in limma)."""
    x = float(x)
    if not np.isfinite(x) or x <= 0:
        return float("inf")
    if x > 1e7:
        return 1.0 / np.sqrt(x)
    if x < 1e-6:
        return 1.0 / x
    y = 0.5 + 1.0 / x
    for _ in range(50):
        tri = float(polygamma(1, y))
        dif = tri * (1 - tri / x) / float(polygamma(2, y))
        y += dif
        if -dif / y < 1e-8:
            break
    return y


@dataclass
class ArmFit:
    """Result of fitting one library type ('arm') with EB-shrunk dispersions."""
    beta: np.ndarray              # (n,) log2 coefficient of interest
    se: np.ndarray                # (n,) its standard error (log2)
    base_mean: np.ndarray         # (n,) mean of normalised counts
    alpha_hat: np.ndarray         # (n,) gene-wise Cox-Reid estimate
    alpha: np.ndarray             # (n,) final (MAP or outlier-kept) dispersion
    converged: np.ndarray         # (n,) IRLS convergence
    testable: np.ndarray          # (n,) row has any positive count
    trend: DispersionTrend | None = None
    prior_var: float = float("nan")
    info: dict = field(default_factory=dict)
    resid_df: float = float("nan")      # libraries - coefficients
    outlier: np.ndarray | None = None   # rows that kept their own dispersion (no prior df)
    mean_count: np.ndarray | None = None  # (n,) mean fitted count per library

    @property
    def prior_df(self) -> float:
        """Prior degrees of freedom equivalent to the log-normal dispersion prior:
        a scaled chi^2_d has Var(log) = trigamma(d/2), so d0 = 2 trigamma^-1(prior_var)."""
        return 2.0 * trigamma_inverse(self.prior_var) if np.isfinite(self.prior_var) else float("inf")

    def dispersion_df(self) -> np.ndarray:
        """Satterthwaite df of the coefficient variance: the Poisson part is known,
        only the overdispersion share f = alpha mu / (1 + alpha mu) is estimated
        with (resid_df + prior_df) df, so df = (resid_df + prior_df) / f^2."""
        n = self.beta.size
        d = np.full(n, self.resid_df + self.prior_df)
        if self.outlier is not None:
            d = np.where(self.outlier, self.resid_df, d)
        mu = self.mean_count if self.mean_count is not None else np.full(n, np.inf)
        am = self.alpha * mu
        f = np.where(np.isfinite(am), am / (1 + am), 1.0)
        return d / np.maximum(f, 1e-6) ** 2

    def hyper(self) -> dict:
        return {"trend": None if self.trend is None else self.trend.to_dict(),
                "prior_var_log_alpha": self.prior_var, **self.info}


def fit_arm(Y: np.ndarray, X: np.ndarray, size_factors: np.ndarray, coef: int = 1,
            alpha_fixed: np.ndarray | None = None, min_alpha: float = 1e-6,
            max_alpha: float | None = None, n_grid: int = 61,
            ridge_sd_log2: float = 10.0, prior_var_floor: float = 0.25,
            eb_method: str = "marginal", unpenalized=(0,),
            mean_cols: np.ndarray | None = None, n_refine: int = 1,
            log_offset: np.ndarray | None = None) -> ArmFit:
    """Fit an NB GLM to every row of one library type and test ``coef``.

    Dispersions (``eb_method="marginal"``, default): Cox-Reid adjusted
    profile likelihood of every row on a log-dispersion grid -> mean trend
    from bin-pooled likelihoods (no row is discarded, so rows whose own
    estimate is at the lower bound still inform the trend) -> log-normal prior
    around the trend whose variance maximises the grid-integrated marginal
    likelihood -> MAP.  ``eb_method="deseq2"`` reproduces the DESeq2 recipe
    (trend on rows above 100*min_alpha; prior variance MAD^2 - trigamma,
    floored) for comparison.  Rows whose gene-wise estimate lies > 2 prior
    SDs above the trend keep the gene-wise value in both variants.
    ``n_refine`` extra passes refit the means at the current dispersions
    before re-profiling (holding a crude initial mean fixed biases the
    Cox-Reid estimates upwards when the design has many nuisance terms).

    If ``alpha_fixed`` is given the dispersion step is skipped.
    """
    Y = np.asarray(Y, dtype=float)
    n, m = Y.shape
    p = X.shape[1]
    if m <= p:
        raise ValueError(f"need more libraries ({m}) than coefficients ({p}) in each arm")
    log_off = np.log(size_factors) if log_offset is None else np.asarray(log_offset, float)
    testable = Y.sum(axis=1) > 0
    norm_all = Y / size_factors
    base_mean = (norm_all if mean_cols is None else norm_all[:, mean_cols]).mean(axis=1)
    beta_out = np.full(n, np.nan)
    se_out = np.full(n, np.nan)
    alpha_hat = np.full(n, np.nan)
    alpha_fin = np.full(n, np.nan)
    conv_out = np.zeros(n, dtype=bool)
    if max_alpha is None:
        max_alpha = max(10.0, float(m))
    prior_prec = np.full(p, 1.0 / (ridge_sd_log2 * LN2) ** 2)
    prior_prec[list(unpenalized)] = 0.0  # never penalise intercept / nuisance columns

    idx = np.where(testable)[0]
    if idx.size == 0:
        return ArmFit(beta_out, se_out, base_mean, alpha_hat, alpha_fin, conv_out, testable)
    Yt = Y[idx]
    if log_off.ndim == 2:
        log_off = log_off[idx]
    trend, prior_var = None, float("nan")
    info: dict = {}

    if alpha_fixed is None:
        # 1. moments start
        norm = Yt / np.exp(log_off)
        H = X @ np.linalg.pinv(X)
        resid = norm - norm @ H.T
        var = (resid ** 2).sum(axis=1) / (m - p)
        mnorm = norm.mean(axis=1)
        inv_off = np.mean(np.exp(-log_off), axis=-1)
        mom = (var - mnorm * inv_off) / np.maximum(mnorm, 1e-8) ** 2
        a0 = np.clip(np.nan_to_num(mom, nan=0.1), min_alpha, max_alpha)
        a_cur = a0
        for _it in range(1 + n_refine):
            # mean fitted at the current dispersion (refined on later passes)
            _b, _c, mu, _cv = irls_nb(Yt, X, log_off, a_cur, prior_prec)
            # 2. gene-wise Cox-Reid estimates on a grid
            grid = np.linspace(np.log(min_alpha), np.log(max_alpha), n_grid)
            with np.errstate(all="ignore"):
                apl = cox_reid_apl_grid(Yt, mu, X, grid)
            # rows whose profile likelihood is not finite everywhere (e.g. a lysate with
            # zero reads in every library -> singular information matrix) carry no usable
            # dispersion information: excluded from trend/prior, given the trend value
            good = np.isfinite(apl).all(axis=1) & np.isfinite(mu).all(axis=1)
            info["n_nonfinite_likelihood"] = int((~good).sum())
            apl = np.where(good[:, None], apl, 0.0)
            la_hat = _grid_argmax_refined(apl, grid)
            a_hat = np.exp(la_hat)
            bm = base_mean[idx]
            if eb_method == "marginal":
                # 3. selection-free trend from bin-pooled likelihoods
                trend, tinfo = pooled_binned_trend(bm[good], apl[good], grid)
                info.update(tinfo)
                a_tr = np.clip(trend(bm), min_alpha, max_alpha)
                # 4. prior variance by integrated marginal likelihood
                prior_var = marginal_prior_var(apl[good], grid, np.log(a_tr[good]))
            elif eb_method == "deseq2":
                # DESeq2-style: trend on rows clearly above the lower bound,
                # prior variance = MAD^2 - trigamma((m-p)/2), floored.
                use = (a_hat > 100 * min_alpha) & (bm > 0) & good
                trend = fit_parametric_trend(bm[use], a_hat[use]) if use.sum() >= 50 else None
                if trend is None:
                    use2 = use if use.sum() >= 20 else np.ones_like(use)
                    trend = fit_local_trend(bm[use2], np.maximum(a_hat[use2], min_alpha))
                    info["trend_fallback"] = True
                a_tr = np.clip(trend(bm), min_alpha, max_alpha)
                r = la_hat[use] - np.log(a_tr[use])
                mad = 1.4826 * np.median(np.abs(r - np.median(r)))
                expected = float(polygamma(1, (m - p) / 2.0))
                prior_var = float(max(mad ** 2 - expected, prior_var_floor))
                info.update(mad_log_alpha=float(mad), expected_sampling_var=expected)
            else:
                raise ValueError(f"unknown eb_method {eb_method!r}")
            info["eb_method"] = eb_method
            # 5. MAP on the grid
            post = apl - 0.5 * (grid[None, :] - np.log(a_tr)[:, None]) ** 2 / prior_var
            la_map = _grid_argmax_refined(post, grid)
            outlier = la_hat > np.log(a_tr) + 2.0 * np.sqrt(prior_var)
            la_fin = np.where(outlier, la_hat, la_map)
            la_fin = np.where(good, la_fin, np.log(a_tr))
            info["n_dispersion_outliers"] = int((outlier & good).sum())
            a_cur = np.exp(la_fin)
        info["n_refine"] = n_refine
        alpha_hat[idx] = a_hat
        a_use = np.exp(la_fin)
    else:
        a_use = np.asarray(alpha_fixed, dtype=float)[idx]
    alpha_fin[idx] = a_use
    beta, cov, _mu, conv = irls_nb(Yt, X, log_off, a_use, prior_prec)
    out_flag = np.zeros(n, dtype=bool)
    if alpha_fixed is None:
        out_flag[idx] = outlier & good
    mcount = np.full(n, np.nan)
    mcount[idx] = np.asarray(_mu).mean(axis=1)
    beta_out[idx] = beta[:, coef] / LN2
    se_out[idx] = np.sqrt(cov[:, coef, coef]) / LN2
    conv_out[idx] = conv
    return ArmFit(beta_out, se_out, base_mean, alpha_hat, alpha_fin, conv_out, testable,
                  trend, prior_var, info, float(m - p), out_flag, mcount)


def usage_design(cond: np.ndarray) -> np.ndarray:
    """Stacked (window, rest-of-gene) design of DEXSeq type; kept for reference
    and tests.  CLIP-DART's default usage fit is the conditional form in
    :func:`fit_usage`, which avoids the upward Cox-Reid dispersion bias this
    design shows for sparse windows (one nuisance coefficient per library)."""
    cond = np.asarray(cond, float)
    m = cond.size
    S = np.vstack([np.eye(m), np.eye(m)])
    win = np.concatenate([np.ones(m), np.zeros(m)])
    return np.column_stack([S, win, win * np.concatenate([cond, np.zeros(m)])])


def fit_usage(Yw: np.ndarray, Yrest: np.ndarray, size_factors: np.ndarray, cond: np.ndarray,
              eb_method: str = "marginal", X: np.ndarray | None = None) -> ArmFit:
    """Differential window usage: change (log2) of the window / rest-of-gene
    count ratio between conditions.

    Conditional NB formulation: window counts are modelled with the
    rest-of-gene count of the same library as exposure,
        y_wj ~ NB(rest_j * exp(a + d * cond_j), alpha_w),
    so depth *and* the lysate effect shared by window and gene cancel, and
    the dispersion of the window share is estimated with a two-parameter
    design (well calibrated, unlike a stacked design with one nuisance term
    per library).  The sampling noise of the rest-of-gene exposure is added
    to the variance analytically (Poisson term sum_j h_j^2 / rest_j).
    """
    Yw = np.asarray(Yw, float)
    Yrest = np.asarray(Yrest, float)
    if X is None:
        X = np.column_stack([np.ones_like(np.asarray(cond, float)), np.asarray(cond, float)])
    off = np.log(Yrest + 0.5)
    fit = fit_arm(Yw, X, size_factors, coef=1, eb_method=eb_method, log_offset=off)
    h = np.linalg.pinv(X)[1]
    extra = (h[None, :] ** 2 / (Yrest + 0.5)).sum(axis=1) / LN2 ** 2
    usable = Yrest.sum(axis=1) > 0
    fit.se = np.where(usable, np.sqrt(fit.se ** 2 + extra), np.nan)
    fit.beta = np.where(usable, fit.beta, np.nan)
    fit.testable = fit.testable & usable
    return fit
