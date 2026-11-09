import json

import numpy as np
import pandas as pd
import pytest

from clipdart import DartConfig, make_dataset, run_dart
from clipdart.cli import main as cli_main
from clipdart.covariance import estimate_omega2
from clipdart.model import bh, gene_level
from clipdart.simulate import SimParams, simulate
from clipdart.substrate import (MixturePrior, fit_gene_mixture_prior, fit_mixture_prior,
                                posterior_substrate)


def test_bh_matches_reference():
    p = np.array([0.01, 0.04, 0.03, 0.2, np.nan, 0.001])
    adj = bh(p)
    ok = np.isfinite(p)
    pv = p[ok]
    n = pv.size
    order = np.argsort(pv)
    ref = np.empty(n)
    ref[order] = np.minimum.accumulate((pv[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    assert np.allclose(adj[ok], np.minimum(ref, 1))
    assert np.isnan(adj[4])


def test_posterior_limits():
    b_g, s2_g = np.array([1.0]), np.array([0.04])
    d, s2_d = np.array([2.0]), np.array([0.25])
    gene_like = MixturePrior.point_mass()
    m, v, _, w = posterior_substrate(b_g, s2_g, d, s2_d, gene_like)
    assert np.isclose(m[0], 1.0) and np.isclose(v[0], 0.04) and np.isclose(w[0], 0.0)
    wide = MixturePrior(np.array([1.0]), np.array([1e6]))
    m, v, _, w = posterior_substrate(b_g, s2_g, d, s2_d, wide)
    assert np.isclose(m[0], 3.0, atol=1e-4) and np.isclose(v[0], 0.29, atol=1e-4) and w[0] > 0.999


def test_posterior_fallbacks():
    pr = MixturePrior(np.array([0.5, 0.5]), np.array([0.0, 1.0]))
    # no rest-of-gene estimate -> window-level estimate
    m, v, _, w = posterior_substrate(np.array([np.nan]), np.array([np.nan]), np.array([np.nan]),
                                     np.array([np.nan]), pr, b_w=np.array([0.7]), s2_w=np.array([0.3]))
    assert np.isclose(m[0], 0.7) and np.isclose(v[0], 0.3)
    # no usage estimate -> gene-level estimate with prior variance of u added
    m, v, _, _ = posterior_substrate(np.array([0.2]), np.array([0.05]), np.array([np.nan]),
                                     np.array([np.nan]), pr)
    assert np.isclose(m[0], 0.2) and np.isclose(v[0], 0.05 + 0.5)


def test_mixture_prior_null_and_alternative():
    rng = np.random.default_rng(0)
    s2 = rng.uniform(0.1, 1.0, 5000)
    d0 = rng.normal(0, np.sqrt(s2))
    # pure noise: (almost) no prior variance; mass may sit on tiny tau2 values
    assert fit_mixture_prior(d0, s2).to_dict()["prior_var_u"] < 0.03
    u = np.where(rng.random(5000) < 0.3, rng.normal(0, 2, 5000), 0.0)
    pr = fit_mixture_prior(u + d0, s2)
    big = pr.weights[pr.tau2 >= 0.64].sum()
    assert 0.2 < big < 0.4
    assert 0.8 < pr.to_dict()["prior_var_u"] / (0.3 * 4) < 1.25


def test_gene_mixture_prior_pools_windows():
    rng = np.random.default_rng(1)
    genes = np.repeat(np.arange(600), 8)
    het = rng.random(600) < 0.2
    T = np.where(het, 1.0, 0.0)[genes]
    s2 = np.full(genes.size, 0.5)
    d = rng.normal(0, np.sqrt(T + s2))
    pr, R = fit_gene_mixture_prior(d, s2, genes)
    assert 0.12 < pr.weights[pr.tau2 >= 0.32].sum() < 0.28      # truth: 20% of genes, T = 1
    p_het = R[:, pr.tau2 >= 0.32].sum(1)
    assert p_het[T > 0].mean() > 0.6 > 0.2 > p_het[T == 0].mean()


def test_omega2_estimator_unbiased():
    rng = np.random.default_rng(2)
    n, m = 20000, 6
    groups = np.repeat([0, 1], 3)
    omega_nat = 0.3
    eps = rng.normal(0, omega_nat, (n, m))
    sfA, sfB = np.exp(rng.normal(0, 0.3, m)), np.exp(rng.normal(0, 0.3, m))
    muA = rng.lognormal(1.5, 1, n)[:, None] * sfA * np.exp(eps)
    muB = rng.lognormal(2.5, 1, n)[:, None] * sfB * np.exp(eps)
    A = rng.poisson(muA * rng.gamma(10, 0.1, muA.shape))
    B = rng.poisson(muB * rng.gamma(10, 0.1, muB.shape))
    est = estimate_omega2(A, sfA, B, sfB, groups)["omega2"]
    truth = omega_nat ** 2 / np.log(2) ** 2
    assert abs(est - truth) / truth < 0.15
    # independent features -> ~0
    C = rng.poisson(muB * rng.gamma(10, 0.1, muB.shape) * np.exp(rng.normal(0, 0.3, (n, m))) / np.exp(eps))
    assert abs(estimate_omega2(A, sfA, C, sfB, groups)["omega2_raw"]) < 0.05 * truth + 0.02


@pytest.fixture(scope="module")
def small_sim():
    p = SimParams(n_genes=250, n_rep=3)
    return simulate(p, seed=11)


def test_end_to_end_outputs(small_sim):
    counts, samples, truth = small_sim
    ds = make_dataset(counts, samples, "ctrl", "trt")
    for mode in ("adaptive", "gene", "window", "none"):
        r = run_dart(ds, DartConfig(substrate=mode, pair_covariance=True))
        t = r.table
        assert len(t) == r.diagnostics["n_windows_tested"]
        assert {"log2FC_binding", "lfcSE_binding", "pvalue", "padj"} <= set(t.columns)
        assert t["pvalue"].between(0, 1).all() or t["pvalue"].isna().any()
        assert np.isfinite(t["log2FC_IP"]).all()
    g = gene_level(r.table)
    assert g["pvalue"].between(0, 1).all()


def test_effects_point_the_right_way(small_sim):
    counts, samples, truth = small_sim
    r = run_dart(make_dataset(counts, samples, "ctrl", "trt"), DartConfig())
    m = r.table.merge(truth, on=["window_id", "gene_id"])
    big = m[np.abs(m.delta) >= 1.0]
    assert np.corrcoef(big.log2FC_binding, big.delta)[0, 1] > 0.6


def test_global_null_calibration():
    p = SimParams(n_genes=400, n_rep=3, global_null=True, frac_iso_genes=0.0)
    counts, samples, _ = simulate(p, seed=5)
    r = run_dart(make_dataset(counts, samples, "ctrl", "trt"), DartConfig(pair_covariance=True))
    pv = r.table["pvalue"].dropna()
    assert np.mean(pv < 0.05) < 0.07
    assert (r.table["padj"] < 0.05).sum() <= 3


def test_input_validation():
    counts, samples, _ = simulate(SimParams(n_genes=30, n_rep=2), seed=0)
    with pytest.raises(ValueError):
        make_dataset(counts, samples.assign(assay="XX"), "ctrl", "trt")
    with pytest.raises(ValueError):
        make_dataset(counts, samples, "ctrl", "nope")
    bad = counts.copy()
    bad.loc[0, samples["sample"].iloc[0]] = -1
    with pytest.raises(ValueError):
        make_dataset(bad, samples, "ctrl", "trt")
    one = samples[~((samples.condition == "trt") & (samples.replicate == 2))]
    with pytest.raises(ValueError):
        make_dataset(counts, one, "ctrl", "trt")


def test_cli_roundtrip(tmp_path):
    assert cli_main(["simulate", "--outdir", str(tmp_path), "--seed", "3", "--set", "n_genes=120", "n_rep=2"]) == 0
    out = tmp_path / "res.tsv"
    assert cli_main(["run", "--counts", str(tmp_path / "counts.tsv"), "--samples", str(tmp_path / "samples.tsv"),
                     "--control", "ctrl", "--treatment", "trt", "--out", str(out),
                     "--gene-out", str(tmp_path / "genes.tsv")]) == 0
    res = pd.read_csv(out, sep="\t")
    assert len(res) > 100
    diag = json.loads((tmp_path / "res.diagnostics.json").read_text())
    assert diag["config"]["pair_covariance"] is False          # v0.2 default
    assert diag["config"]["substrate_inference"] == "robust" and diag["config"]["reference"] == "t"
    assert (tmp_path / "genes.tsv").exists()
