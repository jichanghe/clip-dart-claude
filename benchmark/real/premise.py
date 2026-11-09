#!/usr/bin/env python3
"""Real-data checks of the modelling premises on the NONO eCLIP example.

    python benchmark/real/premise.py data/nono results/real/premise.json
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from clipdart.covariance import contrast_weight, estimate_omega2  # noqa: E402
from clipdart.nbglm import fit_arm, size_factors_poscounts  # noqa: E402


def main(data: str, out: str) -> None:
    c = pd.read_csv(Path(data) / "counts.tsv", sep="\t")
    IN = ["DMSO_IN_1", "DMSO_IN_2", "10R_IN_1", "10R_IN_2"]
    IP = [x.replace("_IN_", "_IP_") for x in IN]
    grp = np.array([0.0, 0, 1, 1])
    X = np.column_stack([np.ones(4), grp])
    G = c.groupby("gene_id")[IN].sum()
    gi = G.index.get_indexer(c.gene_id)
    sfi = size_factors_poscounts(G.to_numpy())
    sfp = size_factors_poscounts(c[IP].to_numpy(), rows=c[IP].sum(axis=1).to_numpy() > 0)
    w, ip = c[IN].to_numpy(float), c[IP].to_numpy(float)
    rest = G.to_numpy()[gi] - w
    res = {}

    # 1. replicate-difference correlations (log2, windows with >=10 reads everywhere)
    corr = {}
    for cond, cols in (("DMSO", [0, 1]), ("10R", [2, 3])):
        sel = (w[:, cols].min(1) >= 10) & (rest[:, cols].min(1) >= 10) & (ip[:, cols].min(1) >= 10)
        lr = lambda a, sf: np.log2((a[:, 0] + .5) / sf[0]) - np.log2((a[:, 1] + .5) / sf[1])
        a = lr(w[sel][:, cols], sfi[cols]); b = lr(rest[sel][:, cols], sfi[cols]); p = lr(ip[sel][:, cols], sfp[cols])
        corr[cond] = {"n": int(sel.sum()), "window_IN_vs_rest_IN": float(np.corrcoef(a, b)[0, 1]),
                      "window_IP_vs_window_IN": float(np.corrcoef(p, a)[0, 1])}
    res["replicate_difference_correlation"] = corr

    # 2. shared lysate variance (proportion cross-moment)
    res["omega2_input_window_vs_rest"] = estimate_omega2(w, sfi, rest, sfi, grp)
    res["omega2_IP_vs_input_window"] = estimate_omega2(ip, sfp, w, sfi, grp)

    # 3. arm-specific dispersion trends (final EB) on windows with >=10 IP and >=10 input reads
    keep = (ip.sum(1) >= 10) & (w.sum(1) >= 10)
    fip = fit_arm(ip[keep], X, sfp)
    fin = fit_arm(w[keep], X, sfi)
    res["dispersion_trend"] = {
        "n_windows": int(keep.sum()),
        **{f"mean_{q}": {"IP": float(fip.trend(np.array([q]))[0]), "IN": float(fin.trend(np.array([q]))[0])}
           for q in (10, 30, 100, 300)}}

    # 4. naive window-vs-gene input comparison: variance double counting
    keep2 = (ip.sum(1) >= 10) & (w.sum(1) >= 20)
    fg = fit_arm(G.to_numpy(), X, sfi)
    fw = fit_arm(w[keep2], X, sfi)
    fr = fit_arm(rest[keep2], X, sfi, alpha_fixed=fg.alpha[gi[keep2]])
    d = fw.beta - fr.beta
    s2 = fw.se ** 2 + fr.se ** 2
    ok = np.isfinite(d) & np.isfinite(s2)
    res["naive_window_vs_rest_input"] = {"n": int(ok.sum()), "mean_z2": float(np.mean(d[ok] ** 2 / s2[ok])),
                                         "median_z2": float(np.median(d[ok] ** 2 / s2[ok])),
                                         "note": "mean 1 / median 0.455 expected under independence and no heterogeneity"}
    res["contrast_weight_2v2"] = contrast_weight(X)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    Path(out).write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
