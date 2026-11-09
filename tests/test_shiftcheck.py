import json

import numpy as np
import pandas as pd

from clipdart.cli import main
from clipdart.shiftcheck import share_shift


def _sim(U=4000, n_per_arm=2, slab=0.0, seed=0, depth=60):
    rng = np.random.default_rng(seed)
    trt = np.r_[np.zeros(n_per_arm), np.ones(n_per_arm)]
    N = rng.poisson(depth, (U, trt.size)) + 5
    lo = rng.normal(-2, 1, U)
    theta = np.where(rng.random(U) < slab, rng.normal(0, 2, U), 0.0)
    lp = lo[:, None] + theta[:, None] * trt[None] + rng.normal(0, 0.2, N.shape)
    A = rng.binomial(N, 1 / (1 + 2.0 ** -lp))
    return A, N - A, trt, theta


def test_no_shift_gives_near_zero_tail():
    A, B, trt, _ = _sim(slab=0.0)
    s = share_shift(A, B, trt).summary()
    assert s["frac_abs_gt_1"] < 0.01
    assert s["n_fdr10"] <= 5


def test_recovers_planted_shift_fraction():
    A, B, trt, theta = _sim(slab=0.15, seed=1)
    true = np.mean(np.abs(theta) > 1)
    s = share_shift(A, B, trt).summary()
    assert abs(s["frac_abs_gt_1"] - true) < 0.03


def test_blocked_design_runs():
    A, B, trt, _ = _sim(n_per_arm=3, slab=0.1, seed=2)
    r = share_shift(A, B, trt, block=np.array(["r1", "r2", "r3"] * 2))
    assert np.isfinite(r.table.log2_share_change).all()


def test_cli_shift_check(tmp_path):
    rng = np.random.default_rng(3)
    rows = []
    for g in range(150):
        for f in range(3):
            for w in range(4):
                rows.append(dict(window_id=f"g{g}f{f}w{w}", gene_id=f"g{g}", feature_id=f"g{g}:f{f}"))
    c = pd.DataFrame(rows)
    libs = ["c_IN_1", "c_IN_2", "t_IN_1", "t_IN_2", "c_IP_1"]
    for l in libs:
        c[l] = rng.poisson(15, len(c))
    c.to_csv(tmp_path / "counts.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": libs, "condition": ["c", "c", "t", "t", "c"],
                  "assay": ["IN", "IN", "IN", "IN", "IP"]}).to_csv(tmp_path / "samples.tsv", sep="\t", index=False)
    assert main(["shift-check", "--counts", str(tmp_path / "counts.tsv"), "--samples", str(tmp_path / "samples.tsv"),
                 "--control", "c", "--treatment", "t", "--outdir", str(tmp_path / "out")]) == 0
    s = json.loads((tmp_path / "out" / "shift_summary.json").read_text())
    assert s["window"]["frac_abs_gt_1"] < 0.02 and "recommendation" in s
