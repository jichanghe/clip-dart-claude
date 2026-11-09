"""Scoring of differential-binding calls against simulation truth.

Truth is joined only here, after every method has finished.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def auroc(score: np.ndarray, label: np.ndarray) -> float:
    """Mann-Whitney AUROC with mid-ranks for ties."""
    label = label.astype(bool)
    n1, n0 = label.sum(), (~label).sum()
    if n1 == 0 or n0 == 0:
        return float("nan")
    r = pd.Series(score).rank(method="average").to_numpy()
    return float((r[label].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def average_precision(score: np.ndarray, label: np.ndarray) -> float:
    """AUPRC as average precision; tied scores are processed as one block."""
    label = label.astype(bool)
    if label.sum() == 0:
        return float("nan")
    df = pd.DataFrame({"s": score, "y": label}).groupby("s", sort=True)["y"].agg(["sum", "count"])
    df = df.iloc[::-1]
    tp = df["sum"].cumsum().to_numpy()
    allp = df["count"].cumsum().to_numpy()
    prec = tp / allp
    rec_gain = df["sum"].to_numpy() / label.sum()
    return float(np.sum(prec * rec_gain))


def score_method(res: pd.DataFrame, truth: pd.DataFrame, universe: pd.Index,
                 thresholds=(0.05, 0.1)) -> dict:
    """``res`` has window_id, log2FC, pvalue, padj.  Windows in the common
    universe that a method did not report are treated as p = 1, not called."""
    t = truth.set_index("window_id").loc[universe]
    r = res.drop_duplicates("window_id").set_index("window_id").reindex(universe)
    p = r["pvalue"].to_numpy(float)
    padj = r["padj"].to_numpy(float)
    lfc = r["log2FC"].to_numpy(float)
    y = t["is_db"].to_numpy(bool)
    out: dict = {"n_universe": int(len(universe)), "n_true_db": int(y.sum()),
                 "frac_p_missing": float(np.mean(~np.isfinite(p)))}
    p1 = np.where(np.isfinite(p), p, 1.0)
    score = -np.log10(np.clip(p1, 1e-300, 1.0))
    if y.any() and (~y).any():
        out["auroc"] = auroc(score, y)
        out["auprc"] = average_precision(score, y)
    for a in thresholds:
        call = np.isfinite(padj) & (padj < a)
        nc = int(call.sum())
        fp = int((call & ~y).sum())
        out[f"calls_{a}"] = nc
        out[f"fp_{a}"] = fp
        out[f"fdp_{a}"] = fp / nc if nc else 0.0
        out[f"tpr_{a}"] = float((call & y).sum() / y.sum()) if y.any() else float("nan")
        out[f"any_fp_{a}"] = int(fp > 0)
    nul = ~y
    pn = p1[nul]
    out["null_p_lt_0.05"] = float(np.mean(pn < 0.05))
    out["null_p_lt_0.01"] = float(np.mean(pn < 0.01))
    if "iso_affected" in t.columns:
        iso = t["iso_affected"].to_numpy(bool)
        for nm, sel in (("iso", nul & iso), ("noniso", nul & ~iso)):
            out[f"null_{nm}_p_lt_0.01"] = float(np.mean(p1[sel] < 0.01)) if sel.any() else float("nan")
    fin = np.isfinite(lfc)
    for nm, sel in (("db", y & fin), ("all", fin)):
        if sel.sum() > 2:
            err = lfc[sel] - t["delta"].to_numpy()[sel]
            out[f"rmse_{nm}"] = float(np.sqrt(np.mean(err ** 2)))
            out[f"mae_{nm}"] = float(np.median(np.abs(err)))
            out[f"bias_{nm}"] = float(np.median(err))
            if nm == "db":
                out["pearson_db"] = float(np.corrcoef(lfc[sel], t["delta"].to_numpy()[sel])[0, 1])
    # sign errors among true-positive calls (directional correctness)
    call = np.isfinite(padj) & (padj < 0.1) & y & fin
    if call.any():
        out["sign_err_tp_0.1"] = float(np.mean(np.sign(lfc[call]) != np.sign(t["delta"].to_numpy()[call])))
    # agreement with the IP-only estimand, to show what IP-only methods estimate
    if "ip_lfc" in t.columns and fin.sum() > 2:
        out["rmse_vs_ip_lfc"] = float(np.sqrt(np.mean((lfc[fin] - t["ip_lfc"].to_numpy()[fin]) ** 2)))
    return out
