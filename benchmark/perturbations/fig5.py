"""Fig. 5 (independent evidence: PUF60 L140P a-c, DDX42 d-e, U2AF1 S34F f) from the result tables.
usage: python3 fig5.py REPO_ROOT OUT.png   (plain matplotlib; panel layout as in the manuscript)"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

R, out = Path(sys.argv[1]) / "results", sys.argv[2]
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 400,
                     "savefig.bbox": "tight", "axes.titlelocation": "left"})
short = {"edgeR interaction (window)": "edgeR (window)", "DESeq2 paired (window)": "DESeq2 (window)",
         "DEWSeq (window, one-sided)": "DEWSeq (window)"}
norm = lambda df: df.assign(method=df.method.replace(short))
order = ["DEWSeq (window)", "DESeq2 (window)", "edgeR (window)", "NB GLM (window)", "NB GLM (feature)",
         "Flipper INf (feature)", "NB GLM (gene)", "Flipper INg (gene)", "CLIP-DART v0.1", "CLIP-DART v0.2"]
P = norm(pd.read_csv(R / "puf60_l140p/score_truth.tsv", sep="\t")).set_index("method")
key = {"nbglm_window": "NB GLM (window)", "nbglm_feature": "NB GLM (feature)", "nbglm_gene": "NB GLM (gene)",
       "flipper_INg": "Flipper INg (gene)", "flipper_INf": "Flipper INf (feature)", "edger_int": "edgeR (window)",
       "deseq2_int_paired": "DESeq2 (window)", "dewseq": "DEWSeq (window)", "dart": "CLIP-DART v0.1",
       "dart_robust_t_indep": "CLIP-DART v0.2"}
PS = pd.read_csv(R / "puf60_l140p/calls_on_input_shifts.tsv", sep="\t"); PS["method"] = PS.method.map(key)
PS = PS.dropna().set_index("method")
D = norm(pd.read_csv(R / "ddx42/ddx42_score_truth.tsv", sep="\t"))
DB = pd.read_csv(R / "ddx42/ddx42_shifted_feature_baseline.tsv", sep="\t").set_index("contrast").iloc[:, 0]
U = pd.read_csv(R / "u2af1_srsf2/u2af1_score_truth.tsv", sep="\t").set_index("method")
rawP = P.loc["raw enrichment change (no test, reference)", "auroc_skipped_vs_unchanged"]
rawU = U.loc["raw enrichment change (no test)", "auroc_CAG_up"]
nn = D.drop_duplicates("method").set_index("method")
d2 = D[D.contrast == "WX-2-23_vs_WX-2-43"].set_index("method"); d3 = D[D.contrast == "PladB_vs_DMSO"].set_index("method")
y = np.arange(len(order))[::-1]
fig, ax = plt.subplots(2, 3, figsize=(6.95, 5.6), sharey=True, gridspec_kw=dict(wspace=0.12, hspace=0.55))


def seps(a):
    for yy in [5.5, 3.5, 1.5]:
        a.axhline(yy, color="#E3E3E3", lw=0.6, zorder=0)


def calls_axis(a, hi):
    a.set_xscale("symlog", linthresh=1); a.set_xlim(-0.3, hi)
    a.set_xticks([0, 10, 100, 1000, 10000]); a.set_xticklabels(["0", "10", "100", "1k", "10k"]); a.set_xlabel("Calls")


def ci(a, tab, col, lo, hi):
    for yy, m in zip(y, order):
        r = tab.loc[m]
        a.errorbar(r[col], yy, xerr=[[r[col] - r[lo]], [r[hi] - r[col]]], fmt="o", ms=3.5, color="#333333", lw=1)


a = ax[0, 0]; seps(a)
a.scatter(P.loc[order, "decreased"], y + 0.15, marker="v", s=18, color="#333333", label="lost", zorder=3)
a.scatter(P.loc[order, "increased"], y - 0.15, marker="^", s=18, facecolor="white", edgecolor="#333333", label="gained", zorder=3)
calls_axis(a, 4e4); a.set_title("PUF60 L140P: calls")
a.legend(loc="center left", bbox_to_anchor=(0.06, 0.5), frameon=False, handletextpad=0.1)
a.set_yticks(y); a.set_yticklabels(order)
a = ax[0, 1]; seps(a); ci(a, P, "auroc_skipped_vs_unchanged", "auroc_lo95", "auroc_hi95")
a.axvline(rawP, color="#6B6B6B", ls="--", lw=1); a.set_xlim(0.52, 0.66)
a.set_xlabel("AUROC, skipped vs unchanged"); a.set_title("PUF60: no method stands out")
a = ax[0, 2]; seps(a)
a.scatter(PS.loc[order, "in_shifted_feature"] * 100, y, s=18, color="#333333", zorder=3)
a.axvline(15, color="#6B6B6B", ls="--", lw=1); a.set_xlim(0, 45)
a.set_xlabel("Calls in shifted features (%)"); a.set_title("PUF60: input-shift calls")
S = [("Near-null", nn.nearnull_calls, nn.nearnull_in_shifted, "#7F7F7F", "o", "WX-2-43_vs_DMSO"),
     ("WX-2-23", d2.calls, d2.calls_in_shifted_feature, "#3B6FB6", "s", "WX-2-23_vs_WX-2-43"),
     ("PladB", d3.calls, d3.calls_in_shifted_feature, "#C9542C", "^", "PladB_vs_DMSO")]
for i, (lab, calls, shf, col, mk, k) in enumerate(S):
    off = [0.22, 0, -0.22][i]
    ax[1, 0].scatter(calls.reindex(order).values, y + off, s=16, color=col, marker=mk, label=lab, zorder=3, edgecolor="white", linewidth=0.3)
    ax[1, 1].scatter(shf.reindex(order).values * 100, y + off, s=16, color=col, marker=mk, zorder=3, edgecolor="white", linewidth=0.3)
    ax[1, 1].axvline(DB[k] * 100, color=col, ls="--", lw=0.9)
for a in ax[1, :2]:
    seps(a)
a = ax[1, 0]; calls_axis(a, 2e4); a.set_title("DDX42: calls")
a.legend(loc="center left", bbox_to_anchor=(0.06, 0.45), frameon=False, handletextpad=0.1)
a.set_yticks(y); a.set_yticklabels(order)
a = ax[1, 1]; a.set_xlim(-2, 65); a.set_xlabel("Calls in shifted features (%)"); a.set_title("DDX42: input-shift calls")
a = ax[1, 2]; seps(a); ci(a, U, "auroc_CAG_up", "lo95", "hi95")
a.axvline(rawU, color="#6B6B6B", ls="--", lw=1); a.set_xlim(0.5, 0.63); a.set_xticks([0.50, 0.55, 0.60])
a.set_xlabel("AUROC, CAG up vs UAG down"); a.set_title("U2AF1 S34F: coarser input best")
for a, l in zip(ax.flat, "abcdef"):
    a.text(-0.75 if l in "ad" else -0.08, 1.02, l, transform=a.transAxes, fontweight="bold", fontsize=9, ha="left", va="bottom")
fig.savefig(out)
print("wrote", out)
