import shutil
import subprocess

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm

from clipdart.nbglm import (fit_arm, fit_usage, irls_nb, nb_logpmf, size_factors_poscounts,
                            usage_design)


def nb_counts(rng, mu, alpha):
    return rng.poisson(mu * rng.gamma(1 / alpha, alpha, size=mu.shape))


def test_nb_logpmf_matches_scipy():
    from scipy.stats import nbinom
    y = np.array([0, 1, 5, 40])
    mu, a = 7.5, 0.3
    r = 1 / a
    ref = nbinom.logpmf(y, r, r / (r + mu))
    assert np.allclose(nb_logpmf(y, mu, a), ref)


def test_size_factors_recover_truth():
    rng = np.random.default_rng(1)
    true = np.array([0.5, 1.0, 2.0, 1.5])
    base = rng.lognormal(3, 1.5, 3000)
    Y = rng.poisson(base[:, None] * true[None, :])
    sf = size_factors_poscounts(Y)
    expected = true / np.exp(np.mean(np.log(true)))
    assert np.allclose(sf, expected, rtol=0.05)


def test_irls_two_group_closed_form():
    # with equal size factors the NB MLE of the group effect is log(mean_t / mean_c)
    rng = np.random.default_rng(2)
    Y = rng.poisson(20, size=(200, 6)).astype(float)
    Y[:, 3:] *= 2
    X = np.column_stack([np.ones(6), [0, 0, 0, 1, 1, 1]])
    beta, cov, mu, conv = irls_nb(Y, X, np.zeros(6), np.full(200, 0.1))
    expect = np.log(Y[:, 3:].mean(1) / Y[:, :3].mean(1))
    assert conv.all()
    assert np.allclose(beta[:, 1], expect, atol=1e-6)


def test_fit_arm_null_calibration_and_dispersion():
    rng = np.random.default_rng(3)
    n, m = 4000, 8
    mu0 = rng.lognormal(3, 1.2, n)
    alpha = 0.05 + 1.0 / mu0
    sf = np.exp(rng.normal(0, 0.3, m))
    Y = nb_counts(rng, mu0[:, None] * sf[None, :], alpha[:, None])
    X = np.column_stack([np.ones(m), np.repeat([0, 1], m // 2)])
    f = fit_arm(Y, X, size_factors_poscounts(Y))
    ok = np.isfinite(f.beta)
    p = 2 * norm.sf(np.abs(f.beta[ok] / f.se[ok]))
    assert 0.03 < np.mean(p < 0.05) < 0.07
    # fitted trend within a factor ~1.6 of the truth across the mean range
    for q in (10.0, 50.0, 300.0):
        assert 0.6 < f.trend(np.array([q]))[0] / (0.05 + 1 / q) < 1.6


def test_fit_arm_detects_effect():
    rng = np.random.default_rng(4)
    n, m = 1000, 6
    mu0 = rng.lognormal(4, 1, n)
    lfc = np.where(np.arange(n) < 200, 2.0, 0.0)
    cond = np.repeat([0, 1], 3)
    mu = mu0[:, None] * 2.0 ** (lfc[:, None] * cond[None, :])
    Y = nb_counts(rng, mu, np.full((n, 1), 0.05))
    f = fit_arm(Y, np.column_stack([np.ones(m), cond]), np.ones(m))
    assert abs(np.median(f.beta[:200]) - 2.0) < 0.15
    assert abs(np.median(f.beta[200:])) < 0.1


def test_usage_design_and_fit():
    X = usage_design(np.array([0, 0, 1, 1]))
    assert X.shape == (8, 6) and np.linalg.matrix_rank(X) == 6
    rng = np.random.default_rng(5)
    n, m = 2000, 6
    cond = np.repeat([0, 1], 3)
    rest_mu = rng.lognormal(5, 1, n)
    win_mu = rest_mu * 0.1
    shift = np.where(np.arange(n) < 300, 1.5, 0.0)
    lys = np.exp(rng.normal(0, 0.4, (n, m)))      # shared lysate effect cancels
    Yr = nb_counts(rng, rest_mu[:, None] * lys, np.full((n, 1), 0.02))
    Yw = nb_counts(rng, win_mu[:, None] * lys * 2.0 ** (shift[:, None] * cond), np.full((n, 1), 0.02))
    u = fit_usage(Yw, Yr, np.ones(m), cond)
    assert abs(np.median(u.beta[:300]) - 1.5) < 0.2
    z = u.beta[300:] / u.se[300:]
    # the usage test is mildly conservative (documented in METHODS.md)
    assert 0.02 < np.mean(np.abs(z) > 1.96) < 0.07


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="R not available")
def test_agrees_with_deseq2(tmp_path):
    chk = subprocess.run(["Rscript", "-e", "suppressMessages(library(DESeq2))"], capture_output=True)
    if chk.returncode != 0:
        pytest.skip("DESeq2 not installed")
    rng = np.random.default_rng(6)
    n, m = 1500, 6
    mu0 = rng.lognormal(3.5, 1, n)
    cond = np.repeat([0, 1], 3)
    lfc = rng.normal(0, 1, n) * (rng.random(n) < 0.2)
    Y = nb_counts(rng, mu0[:, None] * 2.0 ** (lfc[:, None] * cond), (0.05 + 1 / mu0)[:, None])
    keep = Y.sum(1) > 5
    Y = Y[keep]
    pd.DataFrame(Y).to_csv(tmp_path / "y.tsv", sep="\t", index=False, header=False)
    script = f"""
    suppressMessages(library(DESeq2))
    y <- as.matrix(read.delim('{tmp_path / 'y.tsv'}', header=FALSE))
    cd <- data.frame(c=factor(c(0,0,0,1,1,1)))
    d <- DESeq(DESeqDataSetFromMatrix(y, cd, ~c), quiet=TRUE)
    r <- results(d, name='c_1_vs_0')
    write.table(data.frame(r$log2FoldChange, r$lfcSE), '{tmp_path / 'r.tsv'}', sep='\\t', row.names=FALSE)
    """
    subprocess.run(["Rscript", "-e", script], check=True, capture_output=True)
    r = pd.read_csv(tmp_path / "r.tsv", sep="\t").to_numpy()
    f = fit_arm(Y, np.column_stack([np.ones(m), cond]), size_factors_poscounts(Y), eb_method="deseq2")
    ok = np.isfinite(r[:, 0]) & np.isfinite(f.beta)
    assert np.corrcoef(r[ok, 0], f.beta[ok])[0, 1] > 0.99
    assert np.corrcoef(np.log(r[ok, 1]), np.log(f.se[ok]))[0, 1] > 0.9
