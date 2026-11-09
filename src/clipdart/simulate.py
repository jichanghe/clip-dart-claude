"""Simulator for differential eCLIP experiments with known truth.

The generative model is intentionally *not* the CLIP-DART model:

* a lysate x gene random effect (shared by IP, input and every window of the
  gene within a replicate) -- CLIP-DART assumes IP/input independence;
* within-gene substrate shifts (isoform/APA-like) applied either to an
  annotated feature block or to a random run of windows that need not match
  any annotation;
* optional lognormal-Poisson noise instead of gamma-Poisson (NB), and
  optional sporadic count outliers;
* per-window dispersion scatter around separate IP and input trends.

Truth is returned in a separate table and is never passed to any method.
Default noise levels were set from CLIP-DART fits to the public NONO eCLIP
example (separate IP/input dispersion trends; shared lysate variance
~0.15-0.2 log2^2), see benchmark/README.md.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
import pandas as pd

LN2 = np.log(2.0)


@dataclass
class SimParams:
    n_genes: int = 1000
    n_rep: int = 3
    mean_windows: float = 12.0
    max_windows: int = 60
    feature_block_mean: float = 4.0
    gene_abundance_meanlog: float = np.log(4.0)
    gene_abundance_sdlog: float = 1.3
    window_scatter_sdlog: float = 0.6
    frac_expr_change: float = 0.3
    expr_lfc_sd: float = 1.0                 # log2
    frac_iso_genes: float = 0.2
    iso_lfc_sd: float = 1.5                  # log2, window-specific substrate shift
    iso_feature_aligned: float = 0.5         # share of shifts aligned to a feature block
    frac_bound: float = 0.25
    bound_enrich_mean: float = 3.0           # log2 IP/IN enrichment of bound windows
    bound_enrich_sd: float = 1.0
    bg_enrich_sd: float = 0.4
    frac_db_bound: float = 0.15              # differential among bound windows
    frac_db_background: float = 0.01        # de novo gains among background windows
    db_lfc_min: float = 0.5
    db_lfc_max: float = 2.0
    db_frac_loss: float = 0.5
    ip_scale: float = 1.5
    libsize_sdlog: float = 0.35
    shared_lysate_sd: float = 0.3            # natural-log sd of lysate x gene effect
    ip_disp_a0: float = 0.10
    ip_disp_a1: float = 1.0
    in_disp_a0: float = 0.05
    in_disp_a1: float = 0.5
    disp_scatter_sdlog: float = 0.5
    noise: str = "nb"                        # nb | lognormal
    outlier_rate: float = 0.0
    global_null: bool = False

    def to_dict(self) -> dict:
        return {k: (float(v) if isinstance(v, (np.floating,)) else v) for k, v in asdict(self).items()}


def _draw(mu: np.ndarray, alpha: np.ndarray, rng: np.random.Generator, noise: str) -> np.ndarray:
    if noise == "nb":
        lam = mu * rng.gamma(1.0 / alpha, alpha, size=mu.shape)
    elif noise == "lognormal":
        s2 = np.log1p(alpha)
        lam = mu * np.exp(rng.normal(-0.5 * s2, np.sqrt(s2), size=mu.shape))
    else:
        raise ValueError(noise)
    return rng.poisson(lam)


def simulate(params: SimParams | None = None, seed: int = 0):
    """Return (counts, samples, truth) DataFrames."""
    P = params or SimParams()
    rng = np.random.default_rng(seed)
    nw = np.minimum(1 + rng.negative_binomial(2, 2.0 / (2.0 + P.mean_windows - 1), P.n_genes), P.max_windows)
    gene_of = np.repeat(np.arange(P.n_genes), nw)
    W = gene_of.size
    pos = np.concatenate([np.arange(k) for k in nw])

    # feature blocks (contiguous runs inside each gene)
    feat_types = np.array(["CDS", "UTR3", "INTRON", "UTR5"])
    block_id = np.empty(W, dtype=np.int64)
    feat = np.empty(W, dtype=object)
    start = 0
    bcount = 0
    for k in nw:
        i = 0
        while i < k:
            L = int(min(k - i, rng.geometric(1.0 / P.feature_block_mean)))
            block_id[start + i:start + i + L] = bcount
            feat[start + i:start + i + L] = feat_types[rng.integers(0, 4)]
            bcount += 1
            i += L
        start += k

    # substrate abundance and its change
    A = np.exp(rng.normal(P.gene_abundance_meanlog, P.gene_abundance_sdlog, P.n_genes))
    a = A[gene_of] * np.exp(rng.normal(0, P.window_scatter_sdlog, W))
    expr = np.where(rng.random(P.n_genes) < P.frac_expr_change,
                    rng.normal(0, P.expr_lfc_sd, P.n_genes), 0.0)
    u = np.zeros(W)
    iso_gene = rng.random(P.n_genes) < P.frac_iso_genes
    gstart = np.concatenate([[0], np.cumsum(nw)[:-1]])
    for g in np.where(iso_gene & (nw >= 2))[0]:
        s, k = gstart[g], nw[g]
        shift = rng.normal(0, P.iso_lfc_sd)
        if rng.random() < P.iso_feature_aligned:
            blocks = np.unique(block_id[s:s + k])
            if blocks.size < 2:
                continue
            b = rng.choice(blocks)
            sel = np.where(block_id[s:s + k] == b)[0] + s
        else:
            L = int(rng.integers(1, min(5, k - 1) + 1))
            st = int(rng.integers(0, k - L + 1))
            sel = np.arange(s + st, s + st + L)
        u[sel] = shift
    theta = expr[gene_of] + u                              # true substrate log2FC

    # binding
    bound = rng.random(W) < P.frac_bound
    enrich = np.where(bound, rng.normal(P.bound_enrich_mean, P.bound_enrich_sd, W),
                      rng.normal(0, P.bg_enrich_sd, W))
    delta = np.zeros(W)
    if not P.global_null:
        db_b = bound & (rng.random(W) < P.frac_db_bound)
        mag = rng.uniform(P.db_lfc_min, P.db_lfc_max, W)
        sign = np.where(rng.random(W) < P.db_frac_loss, -1.0, 1.0)
        delta[db_b] = (sign * mag)[db_b]
        db_g = (~bound) & (rng.random(W) < P.frac_db_background)
        delta[db_g] = rng.uniform(1.5, 3.0, W)[db_g]

    # libraries
    n = P.n_rep
    conds = np.array([0] * n + [1] * n)
    m = 2 * n
    s_ip = np.exp(rng.normal(0, P.libsize_sdlog, m))
    s_in = np.exp(rng.normal(0, P.libsize_sdlog, m))
    lys = rng.normal(0, P.shared_lysate_sd, (P.n_genes, m))     # lysate x gene effect
    eps = lys[gene_of]

    def disp(a0, a1, mu_ref):
        return (a0 + a1 / np.maximum(mu_ref, 1e-3)) * np.exp(rng.normal(0, P.disp_scatter_sdlog, W))
    in_mean_base = a
    ip_mean_base = P.ip_scale * a * 2.0 ** enrich
    alpha_in = disp(P.in_disp_a0, P.in_disp_a1, in_mean_base)[:, None]
    alpha_ip = disp(P.ip_disp_a0, P.ip_disp_a1, ip_mean_base)[:, None]
    mu_in = s_in[None, :] * in_mean_base[:, None] * 2.0 ** (theta[:, None] * conds[None, :]) * np.exp(eps)
    mu_ip = (s_ip[None, :] * ip_mean_base[:, None]
             * 2.0 ** ((theta + delta)[:, None] * conds[None, :]) * np.exp(eps))
    y_in = _draw(mu_in, alpha_in, rng, P.noise)
    y_ip = _draw(mu_ip, alpha_ip, rng, P.noise)
    if P.outlier_rate > 0:
        for y in (y_in, y_ip):
            o = rng.random(y.shape) < P.outlier_rate
            y[o] = (y[o] + 1) * rng.integers(5, 21, o.sum())

    names_c = [f"ctrl_{{}}_{i + 1}" for i in range(n)]
    names_t = [f"trt_{{}}_{i + 1}" for i in range(n)]
    lib = names_c + names_t
    ip_cols = [x.format("IP") for x in lib]
    in_cols = [x.format("IN") for x in lib]
    wid = [f"w{i:06d}" for i in range(W)]
    gid = [f"g{g:05d}" for g in gene_of]
    counts = pd.DataFrame({"window_id": wid, "gene_id": gid,
                           "feature_id": [f"g{g:05d}_f{b}" for g, b in zip(gene_of, block_id)],
                           "feature_type_top": feat,
                           "chr": "chrS", "start": np.arange(W) * 200, "end": np.arange(W) * 200 + 100,
                           "strand": "+"})
    counts = pd.concat([counts, pd.DataFrame(y_ip, columns=ip_cols), pd.DataFrame(y_in, columns=in_cols)], axis=1)
    samples = pd.DataFrame({
        "sample": ip_cols + in_cols,
        "condition": ["ctrl" if c == 0 else "trt" for c in conds] * 2,
        "assay": ["IP"] * m + ["IN"] * m,
        "replicate": list(np.tile(np.arange(1, n + 1), 2)) * 2,
    })
    truth = pd.DataFrame({"window_id": wid, "gene_id": gid, "delta": delta, "is_db": delta != 0,
                          "bound": bound, "theta": theta, "usage_shift": u, "iso_affected": u != 0,
                          "expr_lfc": expr[gene_of], "ip_lfc": theta + delta})
    return counts, samples, truth
