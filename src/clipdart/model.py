"""CLIP-DART: Decomposed, Adaptive-Resolution Test for differential RBP binding.

Estimand (per window w, log2 scale, treatment vs control):

    delta_w = [log IP_t - log IP_c] - [log SUBSTRATE_t - log SUBSTRATE_c]
            = beta_IP,w - theta_w

i.e. the change in IP signal per unit of available substrate RNA (the same
estimand as the assay x condition interaction of Flipper / DESeq2 / edgeR
interaction models), estimated as the difference of separately fitted arms:

1. IP arm         NB GLM on the window IP counts, own EB dispersions.
2. Substrate arm  theta_w from the input libraries at adaptive resolution
                  (substrate.py): gene-level change of the rest of the gene
                  plus an empirically-Bayes-shrunk window-specific usage
                  change estimated with a DEXSeq-style model.
3. Test           z = delta_hat / sqrt(se_IP^2 + Var(theta_hat)), two-sided
                  normal p-values, Benjamini-Hochberg (with optional
                  DESeq2-style independent filtering on the IP base mean).

The IP and input arms are treated as independent.  When IP and input come
from the same lysate their shared fluctuation actually cancels in delta, so
this makes the test conservative rather than liberal (the size of the shared
component is reported in the diagnostics).
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.stats import norm, cauchy, t as student_t

from . import __version__
from .covariance import estimate_omega2, omega2_by_level
from .io import Dataset
from .nbglm import fit_arm, fit_usage, size_factors_poscounts
from .substrate import (MixturePrior, fit_gene_mixture_prior, fit_mixture_prior, posterior_substrate,
                        robust_eb_pvalue)

SUBSTRATE_MODES = ("adaptive", "gene", "window", "none")


@dataclass
class DartConfig:
    substrate: str = "adaptive"          # adaptive | gene | window | none
    ip_norm: str = "mor"                 # mor | background
    min_ip_count: int = 10               # total IP reads over IP libraries
    independent_filtering: bool = True
    alpha_target: float = 0.1            # FDR level used for independent filtering
    batch_col: str | None = None
    eb_method: str = "marginal"          # marginal | deseq2
    calibrate_usage: bool = False        # estimate kappa for usage variances
    prior_level: str = "gene"            # gene (hierarchical) | window
    pair_covariance: bool = False        # opt-in: subtract lysate-shared IP/input covariance (if paired); off by default
                                         # because it produced false calls in a real-count null (see docs/METHODS.md)
    substrate_inference: str = "robust"      # robust (default; robust EB p-values, AKP 2022) | posterior
    substrate_group_col: str | None = None   # column defining the substrate unit (default: the gene column);
                                             # e.g. "feature_id" = shrink each window toward its exon/intron
    reference: str = "t"                 # t (default; Satterthwaite df for estimated dispersions) | normal


@dataclass
class DartResult:
    table: pd.DataFrame
    diagnostics: dict = field(default_factory=dict)

    def genes(self, gene_col: str = "gene_id") -> pd.DataFrame:
        return gene_level(self.table, gene_col)


def _design(cond: np.ndarray, batch: np.ndarray | None) -> np.ndarray:
    cols = [np.ones_like(cond), cond]
    if batch is not None:
        cols += [batch[:, j] for j in range(batch.shape[1])]
    X = np.column_stack(cols)
    if np.linalg.matrix_rank(X) < X.shape[1]:
        raise ValueError("design matrix is rank deficient (batch confounded with condition?)")
    return X


def bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values; NaNs stay NaN."""
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    n = pv.size
    if n == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    res = np.empty(n)
    res[order] = np.minimum(adj, 1.0)
    out[ok] = res
    return out


def independent_filter(p: np.ndarray, filt: np.ndarray, alpha: float) -> tuple[np.ndarray, float]:
    """DESeq2-like independent filtering: choose the filter quantile (0..0.95)
    whose BH rejections are within 5% of the maximum, taking the smallest
    such quantile; windows below it get padj = NaN."""
    qs = np.arange(0.0, 0.96, 0.05)
    ok = np.isfinite(p) & np.isfinite(filt)
    cuts = np.quantile(filt[ok], qs) if ok.any() else np.zeros_like(qs)
    rej = []
    for c in cuts:
        keep = ok & (filt >= c)
        padj = bh(np.where(keep, p, np.nan))
        rej.append(int(np.nansum(padj < alpha)))
    rej = np.array(rej)
    if rej.max() == 0:
        j = 0
    else:
        j = int(np.argmax(rej >= 0.95 * rej.max()))
    keep = ok & (filt >= cuts[j])
    return bh(np.where(keep, p, np.nan)), float(qs[j])


def _ip_size_factors(Yip: np.ndarray, Yin: np.ndarray, sf_in: np.ndarray, mode: str):
    sf = size_factors_poscounts(Yip, rows=Yip.sum(axis=1) > 0)
    if mode == "mor":
        return sf, {}
    if mode != "background":
        raise ValueError(f"unknown ip_norm {mode!r}")
    # windows with input coverage and below-median enrichment = background
    nip = (Yip / sf).sum(axis=1)
    nin = (Yin / sf_in).sum(axis=1)
    cand = (Yin.sum(axis=1) >= 5) & (Yip.sum(axis=1) >= 5)
    enr = np.log((nip + 1) / (nin + 1))
    bg = cand & (enr <= np.median(enr[cand]))
    if bg.sum() < 200:
        return sf, {"ip_norm_note": "too few background windows; fell back to mor"}
    return size_factors_poscounts(Yip, rows=bg), {"n_background_windows": int(bg.sum())}


def run_dart(ds: Dataset, cfg: DartConfig | None = None) -> DartResult:
    cfg = cfg or DartConfig()
    if cfg.substrate not in SUBSTRATE_MODES:
        raise ValueError(f"substrate must be one of {SUBSTRATE_MODES}")
    t0 = time.time()
    c = ds.counts
    Yip_all = c[ds.ip].to_numpy(float)
    Yin_all = c[ds.inp].to_numpy(float)
    genes = c[ds.gene_col].astype(str).to_numpy()
    gene_codes, gene_index = np.unique(genes, return_inverse=True)
    G = np.zeros((gene_codes.size, len(ds.inp)))
    np.add.at(G, gene_index, Yin_all)

    sf_in = size_factors_poscounts(G, rows=G.sum(axis=1) > 0)
    if cfg.substrate_group_col and cfg.substrate_group_col != ds.gene_col:
        if cfg.substrate_group_col not in c.columns:
            raise ValueError(f"substrate_group_col '{cfg.substrate_group_col}' not in counts")
        grp_lab = c[cfg.substrate_group_col].astype(str).to_numpy()
        gene_codes, gene_index = np.unique(grp_lab, return_inverse=True)
        G = np.zeros((gene_codes.size, len(ds.inp)))
        np.add.at(G, gene_index, Yin_all)
    sf_ip, ipinfo = _ip_size_factors(Yip_all, Yin_all, sf_in, cfg.ip_norm)

    cond_ip = ds.cond_vector(ds.ip)
    cond_in = ds.cond_vector(ds.inp)
    X_ip = _design(cond_ip, ds.batch_matrix(ds.ip, cfg.batch_col))
    X_in = _design(cond_in, ds.batch_matrix(ds.inp, cfg.batch_col))

    keep = Yip_all.sum(axis=1) >= cfg.min_ip_count
    kidx = np.where(keep)[0]
    Yip, Yin = Yip_all[kidx], Yin_all[kidx]
    gidx = gene_index[kidx]
    diag: dict = {"version": __version__, "config": cfg.__dict__.copy(),
                  "n_windows_input": int(len(c)), "n_windows_tested": int(keep.sum()),
                  "n_genes": int(gene_codes.size),
                  "size_factors_IP": dict(zip(ds.ip, sf_ip.round(6).tolist())),
                  "size_factors_IN": dict(zip(ds.inp, sf_in.round(6).tolist())), **ipinfo}

    ip_fit = fit_arm(Yip, X_ip, sf_ip, eb_method=cfg.eb_method)
    diag["ip_arm"] = ip_fit.hyper()

    n = kidx.size
    theta = np.zeros(n)
    theta_var = np.zeros(n)
    p_gene = np.full(n, np.nan)
    wweight = np.full(n, np.nan)
    b_w = s_w = b_g = s_g = d_u = s_u = np.full(n, np.nan)
    bias_m2 = np.zeros(n)          # (1 - B)^2 E[u^2]: second moment of the shrinkage bias (robust mode)
    sub_var_df: list = []          # (variance, df) pieces of the substrate variance, for Satterthwaite

    if cfg.substrate != "none":
        win_fit = fit_arm(Yin, X_in, sf_in, eb_method=cfg.eb_method)
        b_w, s_w = win_fit.beta, win_fit.se
        diag["input_window_arm"] = win_fit.hyper()
    if cfg.substrate in ("adaptive", "gene"):
        used_genes = np.unique(gidx)
        gene_fit = fit_arm(G[used_genes], X_in, sf_in, eb_method=cfg.eb_method)
        diag["input_gene_arm"] = gene_fit.hyper()
        alpha_gene = np.full(gene_codes.size, np.nan)
        alpha_gene[used_genes] = gene_fit.alpha
        rest = G[gidx] - Yin
        a_rest = alpha_gene[gidx]
        a_rest = np.where(np.isfinite(a_rest), a_rest, np.nanmedian(gene_fit.alpha))
        rest_fit = fit_arm(rest, X_in, sf_in, alpha_fixed=a_rest)
        rest_fit.prior_var = gene_fit.prior_var          # dispersions borrowed from the gene fit
        b_g, s_g = rest_fit.beta, rest_fit.se
        if cfg.substrate == "gene":
            prior = MixturePrior.point_mass()
            theta, theta_var, p_gene, wweight = posterior_substrate(b_g, s_g ** 2, np.full(n, np.nan),
                                                                    np.full(n, np.nan), prior, b_w, s_w ** 2)
            sub_var_df = [(theta_var, np.where(np.isfinite(b_g), rest_fit.dispersion_df(), win_fit.dispersion_df()))]
        else:
            if cfg.batch_col is not None:
                diag["usage_note"] = "usage model uses per-library effects; batch is absorbed"
            u_fit = fit_usage(Yin, rest, sf_in, cond_in, eb_method=cfg.eb_method, X=X_in)
            d_u, s_u = u_fit.beta, u_fit.se
            diag["usage_arm"] = u_fit.hyper()
            if cfg.prior_level == "gene":
                prior, R = fit_gene_mixture_prior(d_u, s_u ** 2, gidx)
            else:
                prior, R = fit_mixture_prior(d_u, s_u ** 2, calibrate=cfg.calibrate_usage), None
            theta, theta_var, p_gene, wweight = posterior_substrate(
                b_g, s_g ** 2, d_u, s_u ** 2, prior, b_w, s_w ** 2, component_probs=R)
            if cfg.substrate_inference == "robust":
                theta, theta_var, wweight, bias_m2 = _linear_substrate(
                    b_g, s_g ** 2, d_u, s_u ** 2, prior, b_w, s_w ** 2, R)
            elif cfg.substrate_inference != "posterior":
                raise ValueError("substrate_inference must be 'posterior' or 'robust'")
            has_g = np.isfinite(b_g)
            vg = np.where(has_g, s_g ** 2, 0.0)
            sub_var_df = [(np.where(has_g, vg, theta_var), np.where(has_g, rest_fit.dispersion_df(), win_fit.dispersion_df())),
                          (np.where(has_g, np.maximum(theta_var - vg, 0.0), 0.0), u_fit.dispersion_df())]
            priors = prior.to_dict() | {"level": cfg.prior_level}
            diag["substrate_prior"] = priors
    elif cfg.substrate == "window":
        theta, theta_var, wweight = b_w, s_w ** 2, np.ones(n)
        sub_var_df = [(theta_var, win_fit.dispersion_df())]

    delta = ip_fit.beta - theta
    cov_ip = np.zeros(n)
    if cfg.pair_covariance and cfg.substrate != "none":
        if not _paired(ds):
            diag["pair_covariance_note"] = "IP and input libraries are not paired by (condition, replicate); ignored"
        else:
            ip_aligned = _align_ip_to_input(ds)
            j = [ds.ip.index(s) for s in ip_aligned]
            Yip_al = Yip[:, j]
            ref = b_g if cfg.substrate in ("adaptive", "gene") else b_w
            Yref = (G[gidx] - Yin) if cfg.substrate in ("adaptive", "gene") else Yin
            om, ominfo = omega2_by_level(Yip_al, sf_ip[j], Yref, sf_in, cond_in)
            h_ip = np.linalg.pinv(X_ip)[1][j]
            h_in = np.linalg.pinv(X_in)[1]
            k = float(np.dot(h_ip, h_in))
            ref_var = s_g ** 2 if cfg.substrate in ("adaptive", "gene") else s_w ** 2
            lim = 0.95 * np.minimum(ip_fit.se ** 2, np.minimum(ref_var, theta_var))
            cov_ip = np.clip(np.nan_to_num(om * k), 0.0, np.nan_to_num(lim))
            cov_ip = np.where(np.isfinite(ref), cov_ip, 0.0)
            diag["pair_covariance"] = ominfo | {"contrast_weight": k}
    se = np.sqrt(ip_fit.se ** 2 + theta_var - 2 * cov_ip)
    stat = delta / se
    df = None
    if cfg.reference == "t":
        vip = ip_fit.se ** 2
        num = vip + sum(np.nan_to_num(v) for v, _ in sub_var_df)
        den = vip ** 2 / ip_fit.dispersion_df() + sum(np.nan_to_num(v) ** 2 / np.where(np.isfinite(d), d, np.inf)
                                                     for v, d in sub_var_df)
        df = np.where(den > 0, num ** 2 / np.maximum(den, 1e-300), np.inf)
        diag["satterthwaite_df_median"] = float(np.nanmedian(np.minimum(df, 1e6)))
        diag["ip_prior_df"] = float(ip_fit.prior_df)
    elif cfg.reference != "normal":
        raise ValueError("reference must be 'normal' or 't'")
    if cfg.substrate_inference == "robust":
        pval = robust_eb_pvalue(stat, bias_m2 / se ** 2, df=df)
    elif df is not None:
        pval = 2 * student_t.sf(np.abs(stat), np.minimum(df, 1e6))
    else:
        pval = 2 * norm.sf(np.abs(stat))
    if cfg.independent_filtering:
        padj, q = independent_filter(pval, ip_fit.base_mean, cfg.alpha_target)
        diag["independent_filter_quantile"] = q
    else:
        padj = bh(pval)

    # shared lysate variance diagnostics (not used in the test)
    grp = cond_in
    try:
        diag["omega2_input_window_vs_rest"] = estimate_omega2(Yin, sf_in, G[gidx] - Yin, sf_in, grp, n_boot=50)
        if _paired(ds):
            ip_aligned = _align_ip_to_input(ds)
            Yip_al = c[ip_aligned].to_numpy(float)[kidx]
            sf_al = sf_ip[[ds.ip.index(s) for s in ip_aligned]]
            diag["omega2_IP_vs_input_window"] = estimate_omega2(Yip_al, sf_al, Yin, sf_in, grp, n_boot=50)
    except Exception as e:  # diagnostics must never break the analysis
        diag["omega2_error"] = repr(e)

    out = c.loc[kidx, [ds.window_col, ds.gene_col]].reset_index(drop=True).copy()
    extra = [col for col in ("gene_name", "feature_type_top", "chr", "start", "end", "strand")
             if col in c.columns and col not in out.columns]
    for col in extra:
        out[col] = c.loc[kidx, col].to_numpy()
    out["baseMean_IP"] = ip_fit.base_mean
    out["log2FC_IP"] = ip_fit.beta
    out["lfcSE_IP"] = ip_fit.se
    out["dispersion_IP"] = ip_fit.alpha
    out["log2FC_IN_window"] = b_w
    out["lfcSE_IN_window"] = s_w
    out["log2FC_IN_rest_of_gene"] = b_g
    out["lfcSE_IN_rest_of_gene"] = s_g
    out["log2FC_usage"] = d_u
    out["lfcSE_usage"] = s_u
    out["substrate_window_weight"] = wweight
    out["substrate_p_gene_like"] = p_gene
    out["log2FC_substrate"] = theta
    out["lfcSE_substrate"] = np.sqrt(theta_var)
    out["log2FC_binding"] = delta
    out["lfcSE_binding"] = se
    out["cov_IP_substrate"] = cov_ip
    out["stat"] = stat
    out["pvalue"] = pval
    out["padj"] = padj
    diag["runtime_sec"] = round(time.time() - t0, 3)
    diag["n_padj_lt_0.05"] = int(np.nansum(padj < 0.05))
    diag["n_padj_lt_0.1"] = int(np.nansum(padj < 0.1))
    return DartResult(out, diag)


def _linear_substrate(b_g, s2_g, d, s2_d, prior, b_w, s2_w, R):
    """Linear shrinkage substrate for robust inference.

    Each window gets one shrinkage factor B = tau2 / (tau2 + kappa s2_d), with
    tau2 the (gene-)posterior mean of the usage-shift variance.  The estimator
    b_g + B d has conditional variance s2_g + B^2 kappa s2_d and bias
    -(1 - B) u, whose second moment (1 - B)^2 tau2 is returned for the robust
    EB p-value.  Windows without a usage estimate take B = 0 and the full
    tau2 as bias moment; windows without a rest-of-gene estimate use the
    window-level input (no bias)."""
    b_g, d = np.asarray(b_g, float), np.asarray(d, float)
    has_g = np.isfinite(b_g) & np.isfinite(s2_g)
    has_d = np.isfinite(d) & np.isfinite(s2_d) & (np.asarray(s2_d) > 0)
    tau2 = (R @ prior.tau2) if R is not None else np.full(b_g.size, float(np.sum(prior.weights * prior.tau2)))
    sd = np.where(has_d, s2_d, 1.0) * prior.kappa
    B = np.where(has_d, tau2 / (tau2 + sd), 0.0)
    mean = np.where(has_g, b_g, 0.0) + B * np.where(has_d, d, 0.0)
    var = np.where(has_g, s2_g, np.nan) + B ** 2 * np.where(has_d, sd, 0.0)
    m2 = (1 - B) ** 2 * tau2
    fb = ~has_g & np.isfinite(b_w) & np.isfinite(s2_w)
    mean = np.where(fb, b_w, np.where(has_g, mean, np.nan))
    var = np.where(fb, s2_w, var)
    m2 = np.where(fb, 0.0, np.where(has_g, m2, 0.0))
    weight = np.where(fb, 1.0, np.where(has_g, B, np.nan))
    return mean, var, weight, m2


def _paired(ds: Dataset) -> bool:
    s = ds.samples
    if "replicate" not in s.columns:
        return False
    ip = s[s.assay == "IP"].set_index(["condition", "replicate"]).index
    inp = s[s.assay == "IN"].set_index(["condition", "replicate"]).index
    return ip.is_unique and inp.is_unique and set(ip) == set(inp)


def _align_ip_to_input(ds: Dataset) -> list[str]:
    s = ds.samples
    key = s.set_index("sample")[["condition", "replicate"]]
    ip_by = {tuple(key.loc[x]): x for x in ds.ip}
    return [ip_by[tuple(key.loc[x])] for x in ds.inp]


def gene_level(table: pd.DataFrame, gene_col: str = "gene_id") -> pd.DataFrame:
    """Gene-level summary: Cauchy combination (ACAT) of window p-values, which
    is valid under arbitrary dependence between windows of a gene, plus the
    window with the smallest p-value and its effect."""
    t = table[np.isfinite(table["pvalue"])].copy()
    p = np.clip(t["pvalue"].to_numpy(), 1e-300, 1 - 1e-15)
    t["_c"] = np.tan((0.5 - p) * np.pi)
    g = t.groupby(gene_col)
    res = g["_c"].mean().to_frame("acat_stat")
    res["n_windows"] = g.size()
    res["pvalue"] = cauchy.sf(res["acat_stat"])
    idx = g["pvalue"].idxmin()
    res["top_window"] = t.loc[idx.values, table.columns[0]].values
    res["top_log2FC_binding"] = t.loc[idx.values, "log2FC_binding"].values
    res["padj"] = bh(res["pvalue"].to_numpy())
    return res.drop(columns="acat_stat").reset_index().sort_values("pvalue")
