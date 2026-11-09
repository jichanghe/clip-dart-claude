import numpy as np
from scipy.special import polygamma
from scipy.stats import norm, t as student_t

from clipdart.nbglm import trigamma_inverse
from clipdart.substrate import robust_eb_pvalue


def test_trigamma_inverse_roundtrip():
    for y in [0.3, 1.0, 2.5, 10.0, 200.0]:
        assert abs(trigamma_inverse(float(polygamma(1, y))) - y) < 1e-6 * y


def test_robust_pvalue_reduces_to_normal_and_t():
    z = np.array([0.5, 1.96, 3.0, 5.0])
    assert np.allclose(robust_eb_pvalue(z, np.zeros(4)), 2 * norm.sf(z), atol=1e-12)
    assert np.allclose(robust_eb_pvalue(z, np.zeros(4), df=np.full(4, 7.0)), 2 * student_t.sf(z, 7), atol=1e-12)


def test_robust_pvalue_monotone_and_conservative():
    z = np.full(5, 3.0)
    p = robust_eb_pvalue(z, np.array([0.0, 0.1, 0.5, 1.0, 4.0]))
    assert np.all(np.diff(p) > 0)


def test_robust_pvalue_valid_under_worst_case_bias():
    rng = np.random.default_rng(0)
    m2 = 1.0
    for tt in [1.0, 2.0, 3.0, 5.0]:
        bias = np.where(rng.random(40000) < m2 / tt ** 2, tt, 0.0)
        z = bias + rng.standard_normal(bias.size)
        p = robust_eb_pvalue(z, np.full(z.size, m2))
        assert (p < 0.05).mean() <= 0.05 + 0.005
