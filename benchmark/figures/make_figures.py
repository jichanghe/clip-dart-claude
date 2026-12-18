#!/usr/bin/env python3
"""Draw the NAR main Figures 1-5 and Supplementary Figures S1-S5, S7, and write Supplementary_Data.pdf
and Supplementary_Tables.xlsx, from the result tables in results/.

usage: python3 make_figures.py REPO_ROOT OUT_DIR FLIPPER_REPO
  FLIPPER_REPO: a clone of github.com/YeoLab/flipper (NONO example counts for S7).
Needs matplotlib, pandas, numpy, openpyxl; pandoc with xelatex for the PDF.
These steps are the notebook cells that drew the figures, in order; earlier drafts of a figure are
redrawn and overwritten by later steps, so the final files match the manuscript."""
import os, sys, json
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT, OUT, FLIPPER = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), sys.argv[3]
OUT.mkdir(parents=True, exist_ok=True); (OUT / "supplementary").mkdir(exist_ok=True); os.chdir(OUT)
NONO_DIR = str(OUT / "nono_counts")
import shutil; shutil.copy(ROOT / "benchmark/figures/supplementary_data.md", OUT / "supplementary/supplementary_data.md")
os.environ.setdefault("CS_WORKDIR", str(OUT))

def apply_figure_style(sizes=(8, 7, 7), **_):
    b, m, s = sizes
    plt.rcParams.update({"font.size": b, "axes.titlesize": b, "axes.labelsize": b, "legend.fontsize": m,
                         "xtick.labelsize": s, "ytick.labelsize": s, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlelocation": "left", "axes.titleweight": "normal", "legend.frameon": False,
                         "xtick.direction": "out", "ytick.direction": "out", "savefig.dpi": 400, "savefig.bbox": "tight",
                         "pdf.fonttype": 42, "ps.fonttype": 42})

def panel_letter(ax, letter, dx=-0.18, dy=1.02, case="lower", fontsize=None):
    l = letter.upper() if case == "upper" else letter.lower()
    ax.text(dx, dy, l, transform=ax.transAxes, fontweight="bold", fontsize=fontsize or plt.rcParams["font.size"] + 1, ha="left", va="bottom")

def check_figure(*a, **k):
    pass

# ---- step 1 ----
import os
import json, numpy as np, pandas as pd, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
apply_figure_style(sizes=(8, 7, 7))
plt.rcParams["pdf.fonttype"] = 42
R = str(ROOT / "results") + "/"
RES = {"window": "#0072B2", "feature": "#E69F00", "gene": "#CC79A7", "adaptive": "#4D4D4D"}
order = ["DEWSeq (window)", "DESeq2 (window)", "edgeR (window)", "NB GLM (window)", "NB GLM (feature)",
         "Flipper INf (feature)", "NB GLM (gene)", "Flipper INg (gene)", "CLIP-DART v0.1", "CLIP-DART v0.2"]
res_of = {m: ("adaptive" if "CLIP" in m else m.split("(")[1].rstrip(")")) for m in order}
mk_of = {"DEWSeq (window)": "^", "DESeq2 (window)": "s", "edgeR (window)": "D", "NB GLM (window)": "o",
         "NB GLM (feature)": "o", "Flipper INf (feature)": "v", "NB GLM (gene)": "o", "Flipper INg (gene)": "v",
         "CLIP-DART v0.1": "o", "CLIP-DART v0.2": "s"}
key = {"nbglm_window": "NB GLM (window)", "nbglm_feature": "NB GLM (feature)", "nbglm_gene": "NB GLM (gene)",
       "flipper_INg": "Flipper INg (gene)", "flipper_INf": "Flipper INf (feature)", "edger_int": "edgeR (window)",
       "deseq2_int_paired": "DESeq2 (window)", "dewseq": "DEWSeq (window)", "dart": "CLIP-DART v0.1",
       "dart_robust_t_indep": "CLIP-DART v0.2"}
y = np.arange(len(order))[::-1]
def seps(a, ys=(5.5, 3.5, 1.5)):
    for yy in ys: a.axhline(yy, color="#E3E3E3", lw=0.6, zorder=0)
def L(a, s): panel_letter(a, s, case="upper", dx=-0.04 if a.get_yticklabels() == [] else -0.18)

# ---------------- Figure 2 ----------------
sh = pd.read_csv(R + "semisyn/shift_summary_py.tsv", sep="\t").set_index(["contrast", "level"]).frac_abs_gt_1 * 100
ea = pd.read_csv(R + "encode/encode_shift_all.tsv", sep="\t")
enc = ea[ea.kind.isin(["pair", "null_K562", "null_HepG2"])].assign(g=lambda d: np.where(d.kind == "pair", "pair", "same"))
LP = {k: json.load(open(R + f"puf60_l140p/shift_summary_{k}.json")) for k in ["real", "mock"]}
# Fig 2A: shift-check validation on simulated input at real PUF60 depths (results/fig2a_validation.tsv, made by
# benchmark/figures/fig2a_validation.py); values in %: (truth, shift-check, edgeR-based)
_v = pd.read_csv(str(ROOT / "results") + "/fig2a_validation.tsv", sep="\t")
VAL = {(("6% shifted" if r.scenario == "Shifted" else r.scenario), r.level): (r.truth * 100, r.shift_check * 100, r.edger_based * 100) for r in _v.itertuples()}
fig = plt.figure(figsize=(7.0, 4.3))
gs = fig.add_gridspec(2, 5, width_ratios=[1, 1, 0.38, 1, 1], wspace=0.08, hspace=0.75)
cols = {("A", "feature"): gs[0, 0], ("A", "window"): gs[0, 1], ("B", "feature"): gs[0, 3], ("B", "window"): gs[0, 4],
        ("C", "feature"): gs[1, 0], ("C", "window"): gs[1, 1], ("D", "feature"): gs[1, 3], ("D", "window"): gs[1, 4]}
ax2 = {k: fig.add_subplot(v) for k, v in cols.items()}
def frame2(p, rows, xmax, ref=True):
    for lev in ["feature", "window"]:
        a = ax2[(p, lev)]; a.set_ylim(-0.6, len(rows) - 0.4); a.set_xlim(-0.6, xmax)
        a.set_yticks(range(len(rows))[::-1]); a.set_yticklabels(rows if lev == "feature" else [])
        if lev == "window": a.tick_params(axis="y", length=0)
        a.set_title("Exons and introns" if lev == "feature" else "Windows", fontsize=7, loc="center")
        a.set_xlabel("Shifted > 2-fold (%)" if lev == "feature" else "")
        if ref: a.axvline(1, color="#6B6B6B", ls="--", lw=0.8, zorder=0)
# A
rowsA = ["No shifts", "6% shifted"]; frame2("A", rowsA, 15.5, ref=False)
for lev in ["feature", "window"]:
    a = ax2[("A", lev)]
    for i, sc in enumerate(rowsA):
        yy = 1 - i; t, sc_v, ed = VAL[(sc, lev)]
        a.plot([t, t], [yy - 0.3, yy + 0.3], color="#333333", ls="--", lw=1)
        if sc_v is not None: a.scatter(sc_v, yy + 0.1, s=22, color="#333333", zorder=3)
        if ed is not None: a.scatter(ed, yy - 0.1, s=22, facecolor="white", edgecolor="#333333", marker="s", zorder=3)
        if sc_v is None and ed is None: a.text(7.5, yy, "not recorded", ha="center", va="center", fontsize=7, color="#6B6B6B")
        elif ed is None: a.text(t + 1.5, yy - 0.12, "edgeR-based:\nnot recorded", ha="left", va="center", fontsize=7, color="#6B6B6B")
ax2[("A", "window")].legend(handles=[Line2D([], [], marker="o", ls="", color="#333333", label="shift-check"),
    Line2D([], [], marker="s", ls="", mfc="white", mec="#333333", label="edgeR-based"),
    Line2D([], [], ls="--", color="#333333", label="truth")], loc="upper right", bbox_to_anchor=(1.02, 1.0), handlelength=1.2, borderaxespad=0.1)
# B
rowsB = ["MCF10A vs MDA-MB-231", "replicate mock", "MDA-MB-436 vs SUM149", "replicate mock "]
frame2("B", rowsB, 21)
for lev in ["feature", "window"]:
    v = [sh[("C1_real", lev)], sh[("C1_mock", lev)], sh[("C2_real", lev)], sh[("C2_mock", lev)]]
    ax2[("B", lev)].scatter(v, [3, 2, 1, 0], s=22, color=["#333333", "#9E9E9E"] * 2, zorder=3)
# C
rowsC = ["K562 vs HepG2 (15)", "Same line (14)"]; frame2("C", rowsC, 21)
rng = np.random.default_rng(1)
for lev in ["feature", "window"]:
    a = ax2[("C", lev)]
    for yy, g in [(1, "pair"), (0, "same")]:
        v = enc[(enc.g == g) & (enc.level == lev)].gt1.values * 100
        a.scatter(v, yy + rng.uniform(-0.18, 0.18, len(v)), s=10, color="#333333", alpha=0.6, lw=0, zorder=3)
        a.plot([np.median(v)] * 2, [yy - 0.3, yy + 0.3], color="#000000", lw=1.8, zorder=4)
# D
rowsD = ["Wild type vs L140P", "Mock"]; frame2("D", rowsD, 21)
for lev in ["feature", "window"]:
    ax2[("D", lev)].scatter([LP["real"][lev]["frac_abs_gt_1"] * 100, LP["mock"][lev]["frac_abs_gt_1"] * 100], [1, 0], s=22, color=["#333333", "#9E9E9E"], zorder=3)
heads = {"A": "Validation on simulated input", "B": "PUF60 cell lines", "C": "ENCODE size-matched inputs", "D": "PUF60 L140P"}
for p, h in heads.items():
    a = ax2[(p, "feature")]
    a.text(0, 1.30, h, transform=a.transAxes, fontsize=8, ha="left", va="bottom")
    a.text(-0.95 if p in "AC" else -0.95, 1.30, p, transform=a.transAxes, fontsize=9, fontweight="bold", ha="left", va="bottom")
# Shows: Figure 2, input share shifts: dot plots of % of exons/introns and windows shifting >2-fold. PUF60 cell lines 15.8% and 5.9% of features; ENCODE cross-line medians 5.8% and 9.5%; L140P 5.2% and 1.0%.
# Methods: fig2_input_shifts.pdf
# 1. Shift rates are shift-check's P(|theta| > 1 log2), times 100, from the result tables of the 0.2.0 bundle.
# 2. Panel A plots the validation values as recorded in the manuscript text; the validation run's own table was not kept, so values it did not record are marked.
# 3. Panel B: PUF60 cell-line contrasts and replicate mocks (semisyn/shift_summary_py.tsv).
# 4. Panel C: 15 K562-vs-HepG2 and 14 same-line designs (encode_shift_all.tsv); points jittered vertically, thick tick = median.
# 5. Panel D: wild type vs L140P and its mock (puf60_l140p/shift_summary_*.json). Dashed line at 1% in B-D.
fig.savefig("fig2_input_shifts.pdf")
check_figure(fig, "fig2_input_shifts.pdf", final_width_in=7.0, min_pt=7)
plt.close(fig)

# ---------------- Figure 3 ----------------
S = pd.read_csv(R + "semisyn/semisyn_decoyrate_summary_v2.tsv", sep="\t")
S = S[S.method.isin(key)].assign(m=lambda d: d.method.map(key))
rates = ["0%", "1%", "4/2%", "measured"]
dash = {"DEWSeq (window)": (0, (1, 1)), "DESeq2 (window)": (0, (4, 1.5)), "edgeR (window)": (0, (2, 1, 1, 1)), "NB GLM (window)": "-",
        "NB GLM (feature)": "-", "Flipper INf (feature)": (0, (4, 1.5)), "NB GLM (gene)": "-", "Flipper INg (gene)": (0, (4, 1.5)),
        "CLIP-DART v0.1": "-", "CLIP-DART v0.2": (0, (4, 1.5))}
fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.3), gridspec_kw=dict(wspace=0.35))
a = ax[0]
for m in order:
    d = S[S.m == m].set_index("rate").reindex(rates)
    a.plot(range(4), d.fdp, color=RES[res_of[m]], marker=mk_of[m], ms=4, lw=1.2, ls=dash[m], label=m, mfc="white" if "v0.2" in m or "Flipper" in m else RES[res_of[m]])
a.axhline(0.10, color="#6B6B6B", ls="--", lw=0.9)
a.set_xticks(range(4)); a.set_xticklabels(["0%", "1%", "4%/2%", "measured"])
a.set_xlabel("Planted input-share shifts (features/windows)"); a.set_ylabel("False discovery proportion")
a.set_ylim(-0.02, 0.68); a.margins(x=0.06); a.set_title("FDP rises with the shift rate")
a = ax[1]; d = S[S.rate == "measured"].set_index("m")
for m in order:
    a.scatter(d.loc[m, "fdp"], d.loc[m, "tpr"] * 100, color=RES[res_of[m]], marker=mk_of[m], s=26, zorder=3,
              facecolor="white" if "v0.2" in m or "Flipper" in m else RES[res_of[m]], edgecolor=RES[res_of[m]], linewidth=1.1)
a.axvline(0.10, color="#6B6B6B", ls="--", lw=0.9)
a.set_xlabel("False discovery proportion"); a.set_ylabel("True-positive rate (%)")
a.set_xlim(-0.03, 0.68); a.set_ylim(-0.8, 22); a.set_title("At the measured rate, power costs errors")
h = [Line2D([], [], color=RES[res_of[m]], marker=mk_of[m], ls=dash[m], lw=1.2, ms=4, label=m,
            mfc="white" if "v0.2" in m or "Flipper" in m else RES[res_of[m]]) for m in order]
fig.legend(handles=h, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.17), handlelength=2.4, columnspacing=1.2)
panel_letter(ax[0], "A", case="upper"); panel_letter(ax[1], "B", case="upper")
# Shows: Figure 3, semi-synthetic FDP: line plot of FDP across planted shift rates per method, and TPR vs FDP at the measured rate. Gene-level FDP 0.587 at the measured rate; window-level FDP 0-0.016 with TPR at most 1.0%.
# Methods: fig3_semisynthetic_fdp.pdf
# 1. Semi-synthetic PUF60 counts with planted binding changes and planted input-share shifts at 0%, 1%, 4%/2% and the measured rate.
# 2. Each method called at Benjamini-Hochberg 0.10; FDP and TPR are means over 3 seeds (semisyn_decoyrate_summary_v2.tsv).
# 3. Colour = input resolution (blue window, orange feature, pink gene, grey CLIP-DART); marker and dash tell methods apart.
# 4. Dashed line at the FDR target 0.10.
fig.savefig("fig3_semisynthetic_fdp.pdf")
check_figure(fig, "fig3_semisynthetic_fdp.pdf", final_width_in=7.0, min_pt=7)
plt.close(fig)

# ---------------- Figure 4 ----------------
CS = pd.read_csv(R + "puf60/comp_summary.tsv", sep="\t")
cmap = {"Paired NB GLM, window input": "NB GLM (window)", "Paired NB GLM, feature input": "NB GLM (feature)",
        "Paired NB GLM, gene input": "NB GLM (gene)", "edgeR-QL interaction (window input)": "edgeR (window)",
        "DESeq2 interaction, paired (window input)": "DESeq2 (window)", "DEWSeq (window input, one-sided)": "DEWSeq (window)",
        "Flipper INf (feature input)": "Flipper INf (feature)", "Flipper INg (gene input)": "Flipper INg (gene)",
        "CLIP-DART v0.1": "CLIP-DART v0.1", "CLIP-DART v0.2 (default)": "CLIP-DART v0.2"}
CS["m"] = CS.method.map(cmap)
C1 = CS[CS.contrast == "MCF10A_vs_MDAMB231"].set_index("m"); C2 = CS[CS.contrast == "MDAMB436_vs_SUM149"].set_index("m")
RS = pd.read_csv(R + "real/summary.tsv", sep="\t"); RS = RS[RS.contrast == "real"]
NONO = RS[RS.method.isin(key)].assign(m=lambda d: d.method.map(key)).set_index("m").calls_0_05
CP = pd.read_csv(R + "puf60/calls_profile.tsv", sep="\t")
bg = CP[CP.set.str.startswith("background")].drop_duplicates("contrast").set_index("contrast").ss3_up * 100
top = pd.read_csv(R + "puf60/signature_deciles.tsv", sep="\t").query("windows=='intronic' and decile==10").ss3_up.iloc[0] * 100
fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.4), sharey=True, gridspec_kw=dict(wspace=0.1))
sets = [("PUF60 MCF10A vs MDA-MB-231", C1.calls, "o", 0.22), ("PUF60 MDA-MB-436 vs SUM149", C2.calls, "s", 0.0), ("NONO", NONO, "^", -0.22)]
a = ax[0]; seps(a)
for lab, v, mk, off in sets:
    vv = v.reindex(order)
    for yy, m in zip(y, order):
        if pd.isna(vv[m]): a.text(0.02, yy + off, "n.d.", fontsize=7, va="center", ha="left", color="#6B6B6B", transform=a.get_yaxis_transform())
        else: a.scatter(vv[m], yy + off, marker=mk, s=18, color=RES[res_of[m]], edgecolor="white", linewidth=0.3, zorder=3)
a.set_xscale("symlog", linthresh=1); a.set_xlim(-0.3, 2e5)
a.set_xticks([0, 10, 100, 1000, 10000, 100000]); a.set_xticklabels(["0", "10", "100", "1k", "10k", "100k"])
a.set_xlabel("Calls (BH 0.05)"); a.set_title("Calls follow input resolution")
a.set_yticks(y); a.set_yticklabels(order); a.set_ylim(-0.6, 9.6)
for t, m in zip(a.get_yticklabels(), order): t.set_color("#000000")
a.legend(handles=[Line2D([], [], marker=mk, ls="", color="#4D4D4D", label=lab) for lab, _, mk, _ in sets],
         loc="lower left", bbox_to_anchor=(0.0, 1.07), ncol=1, borderaxespad=0, handletextpad=0.2)
a = ax[1]; seps(a)
for (lab, t, mk, off) in [("MCF10A vs MDA-MB-231", C1, "o", 0.15), ("MDA-MB-436 vs SUM149", C2, "s", -0.15)]:
    vv = t.ss3_up.reindex(order) * 100
    for yy, m in zip(y, order):
        if pd.isna(vv[m]): a.text(0.4, yy + off, "no calls", fontsize=7, va="center", color="#6B6B6B")
        else: a.scatter(vv[m], yy + off, marker=mk, s=18, color=RES[res_of[m]], edgecolor="white", linewidth=0.3, zorder=3)
for c, ls in [("MCF10A_vs_MDAMB231", (0, (4, 2))), ("MDAMB436_vs_SUM149", (0, (1, 1.5)))]:
    a.axvline(bg[c], color="#6B6B6B", ls=ls, lw=0.9)
a.axvline(top, color="#000000", lw=1)
a.text(top - 0.3, 9.95, f"top bound decile\n{top:.1f}%", ha="right", va="bottom", fontsize=7)
a.text(bg.max() + 0.3, 9.95, f"background\n{bg.min():.1f}% (dash), {bg.max():.1f}% (dot)", ha="left", va="bottom", fontsize=7, color="#6B6B6B")
a.set_xlim(0, 17); a.set_xlabel("Calls 0–50 nt upstream of a 3′ splice site (%)")
a.set_title("No call set carries the PUF60 signature", pad=26)
panel_letter(ax[0], "A", case="upper", dx=-0.62); panel_letter(ax[1], "B", case="upper", dx=-0.05)
fig.legend(handles=[Line2D([], [], marker="o", ls="", color=RES[r], label=f"{r} input" if r != "adaptive" else "CLIP-DART") for r in RES],
           loc="lower center", ncol=4, bbox_to_anchor=(0.55, -0.1))
# Shows: Figure 4, real-data calls: dot plot of calls per method in two PUF60 contrasts and NONO (log), and share of calls at 3' splice sites. Calls range 649 to 84,320 in the first PUF60 contrast; 1.5-5.3% at splice sites vs 15.8% top decile.
# Methods: fig4_real_calls.pdf
# 1. Calls at BH 0.05 per method on the two PUF60 cell-line contrasts (puf60/comp_summary.tsv) and NONO (real/summary.tsv).
# 2. Zero calls drawn at 0 on a symmetric-log axis; n.d. = method not run on that dataset.
# 3. Panel B: share of each call set whose window ends 0-50 nt upstream of a 3' splice site (comp_summary ss3_up).
# 4. Grey lines: same share among a 5% sample of tested windows (calls_profile.tsv); black line: most strongly bound intronic decile (signature_deciles.tsv).
# 5. Colour = input resolution; marker = dataset.
fig.savefig("fig4_real_calls.pdf")
check_figure(fig, "fig4_real_calls.pdf", final_width_in=7.0, min_pt=7)
plt.close(fig)
print("bg", bg.round(2).to_dict(), "top", round(top, 2))

# ---- step 2 ----
apply_figure_style(sizes=(8, 7, 7)); plt.rcParams["pdf.fonttype"] = 42
# ---------------- Figure 2 (one row per panel) ----------------
fig, AX = plt.subplots(4, 2, figsize=(7.0, 6.4), gridspec_kw=dict(wspace=0.06, hspace=0.95, height_ratios=[2, 4, 2, 2]))
rowsets = {0: ["No shifts", "6% shifted"], 1: ["MCF10A vs MDA-MB-231", "replicate mock", "MDA-MB-436 vs SUM149", "replicate mock "],
           2: ["K562 vs HepG2 (15 designs)", "Same line (14 designs)"], 3: ["Wild type vs L140P", "Mock"]}
for r, rows in rowsets.items():
    for c, lev in enumerate(["feature", "window"]):
        a = AX[r, c]; a.set_ylim(-0.6, len(rows) - 0.4); a.set_xlim(-0.6, 21)
        a.set_yticks(range(len(rows))[::-1]); a.set_yticklabels(rows if c == 0 else [])
        if c == 1: a.tick_params(axis="y", length=0)
        if r == 0: a.set_title("Exons and introns" if lev == "feature" else "Windows", loc="center", pad=14)
        if r == 3: a.set_xlabel("Shifted more than 2-fold (%)")
        if r > 0: a.axvline(1, color="#6B6B6B", ls="--", lw=0.8, zorder=0)
for c, lev in enumerate(["feature", "window"]):
    a = AX[0, c]
    for i, sc in enumerate(rowsets[0]):
        yy = 1 - i; t, sc_v, ed = VAL[(sc, lev)]
        a.plot([t, t], [yy - 0.32, yy + 0.32], color="#333333", ls="--", lw=1)
        if sc_v is not None: a.scatter(sc_v, yy, s=22, color="#333333", zorder=3)
        if ed is not None: a.scatter(ed, yy, s=24, facecolor="white", edgecolor="#333333", marker="s", zorder=3, linewidth=1)
        miss = [n for n, v in [("shift-check", sc_v), ("edgeR-based", ed)] if v is None]
        if miss: a.text(11, yy, " and ".join(miss) + " value not recorded", ha="center", va="center", fontsize=7, color="#6B6B6B")
AX[0, 1].legend(handles=[Line2D([], [], marker="o", ls="", color="#333333", label="shift-check"),
    Line2D([], [], marker="s", ls="", mfc="white", mec="#333333", label="edgeR-based"),
    Line2D([], [], ls="--", color="#333333", label="truth")], loc="lower left", bbox_to_anchor=(1.01, 0.0), handlelength=1.4, borderaxespad=0)
for c, lev in enumerate(["feature", "window"]):
    v = [sh[("C1_real", lev)], sh[("C1_mock", lev)], sh[("C2_real", lev)], sh[("C2_mock", lev)]]
    AX[1, c].scatter(v, [3, 2, 1, 0], s=22, color=["#333333", "#9E9E9E"] * 2, zorder=3)
    a = AX[2, c]; rng = np.random.default_rng(1)
    for yy, g in [(1, "pair"), (0, "same")]:
        vv = enc[(enc.g == g) & (enc.level == lev)].gt1.values * 100
        a.scatter(vv, yy + rng.uniform(-0.2, 0.2, len(vv)), s=10, color="#333333", alpha=0.6, lw=0, zorder=3)
        a.plot([np.median(vv)] * 2, [yy - 0.32, yy + 0.32], color="#000000", lw=1.8, zorder=4)
    AX[3, c].scatter([LP["real"][lev]["frac_abs_gt_1"] * 100, LP["mock"][lev]["frac_abs_gt_1"] * 100], [1, 0], s=22, color=["#333333", "#9E9E9E"], zorder=3)
heads = ["Validation on simulated input at real depths", "PUF60 cell lines: shifts in the real contrasts, none in mocks",
         "ENCODE size-matched inputs: points, designs; ticks, medians", "PUF60 wild type versus L140P"]
for r, (h, p) in enumerate(zip(heads, "ABCD")):
    AX[r, 0].text(-0.55, 1.12 if r else 1.42, p, transform=AX[r, 0].transAxes, fontsize=9, fontweight="bold", va="bottom")
    AX[r, 0].text(-0.48, 1.12 if r else 1.42, h, transform=AX[r, 0].transAxes, fontsize=8, va="bottom")
# Shows: Figure 2, input share shifts: dot plots of % of exons/introns and windows shifting >2-fold. PUF60 cell lines 15.8% and 5.9% of features; ENCODE cross-line medians 5.8% and 9.5%; L140P 5.2% and 1.0%.
# Changed: one row per panel instead of a 2x2 grid, so row labels no longer collide; legend moved outside panel A.
# Methods: fig2_input_shifts.pdf
# 1. Shift rates are shift-check's P(|theta| > 1 log2), times 100, from the result tables of the 0.2.0 bundle.
# 2. Panel A plots the validation values as recorded in the manuscript text; the validation run's own table was not kept, so values it did not record are marked.
# 3. Panel B: PUF60 cell-line contrasts and replicate mocks (semisyn/shift_summary_py.tsv).
# 4. Panel C: 15 K562-vs-HepG2 and 14 same-line designs (encode_shift_all.tsv); points jittered vertically, thick tick = median.
# 5. Panel D: wild type vs L140P and its mock (puf60_l140p/shift_summary_*.json). Dashed line at 1% in B-D.
fig.savefig("fig2_input_shifts.pdf")
check_figure(fig, "fig2_input_shifts.pdf", final_width_in=7.0, min_pt=7)
plt.close(fig)

# ---------------- Figure 4 ----------------
fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.4), sharey=True, gridspec_kw=dict(wspace=0.1))
a = ax[0]; seps(a)
for lab, v, mk, off in sets:
    vv = v.reindex(order)
    for yy, m in zip(y, order):
        if pd.isna(vv[m]): a.text(-0.2, yy + off, "n.d.", fontsize=7, va="center", ha="left", color="#6B6B6B")
        else: a.scatter(vv[m], yy + off, marker=mk, s=18, color=RES[res_of[m]], edgecolor="white", linewidth=0.3, zorder=3)
a.set_xscale("symlog", linthresh=1); a.set_xlim(-0.3, 2e5)
a.set_xticks([0, 10, 100, 1000, 10000, 100000]); a.set_xticklabels(["0", "10", "100", "1k", "10k", "100k"])
a.set_xlabel("Calls (BH 0.05)"); a.set_title("Calls follow input resolution")
a.set_yticks(y); a.set_yticklabels(order); a.set_ylim(-0.6, 9.6)
a = ax[1]; seps(a)
for (lab, t, mk, off) in [("MCF10A vs MDA-MB-231", C1, "o", 0.22), ("MDA-MB-436 vs SUM149", C2, "s", 0.0)]:
    vv = t.ss3_up.reindex(order) * 100
    for yy, m in zip(y, order):
        if pd.isna(vv[m]): a.text(0.4, yy + off, "no calls", fontsize=7, va="center", color="#6B6B6B")
        else: a.scatter(vv[m], yy + off, marker=mk, s=18, color=RES[res_of[m]], edgecolor="white", linewidth=0.3, zorder=3)
for c, ls in [("MCF10A_vs_MDAMB231", (0, (4, 2))), ("MDAMB436_vs_SUM149", (0, (1, 1.5)))]:
    a.axvline(bg[c], color="#6B6B6B", ls=ls, lw=0.9)
a.axvline(top, color="#000000", lw=1)
a.text(bg.max() + 0.4, 8.0, f"background of\ntested windows\n{bg.iloc[0]:.1f}% (dashes)\n{bg.iloc[1]:.1f}% (dots)", ha="left", va="center", fontsize=7, color="#6B6B6B")
a.text(top - 0.4, 3.0, f"most strongly\nbound intronic\ndecile, {top:.1f}%", ha="right", va="center", fontsize=7)
a.set_xlim(0, 17); a.set_xlabel("Calls 0–50 nt upstream of a 3′ splice site (%)")
a.set_title("No call set carries the PUF60 signature")
panel_letter(ax[0], "A", case="upper", dx=-0.62); panel_letter(ax[1], "B", case="upper", dx=-0.05)
fig.legend(handles=[Line2D([], [], marker=mk, ls="", color="#4D4D4D", label=lab) for lab, _, mk, _ in sets]
           + [Line2D([], [], marker="o", ls="", color=RES[r], label=f"{r} input" if r != "adaptive" else "CLIP-DART") for r in RES],
           loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.17), columnspacing=1.4)
# Shows: Figure 4, real-data calls: dot plot of calls per method in two PUF60 contrasts and NONO (log), and share of calls at 3' splice sites. Calls range 649 to 84,320 in the first PUF60 contrast; 1.5-5.3% at splice sites vs 15.8% top decile.
# Changed: reference-line labels moved inside the plot so they no longer overlap; dataset and colour keys merged below.
# Methods: fig4_real_calls.pdf
# 1. Calls at BH 0.05 per method on the two PUF60 cell-line contrasts (puf60/comp_summary.tsv) and NONO (real/summary.tsv).
# 2. Zero calls drawn at 0 on a symmetric-log axis; n.d. = method not run on that dataset.
# 3. Panel B: share of each call set whose window ends 0-50 nt upstream of a 3' splice site (comp_summary ss3_up).
# 4. Grey lines: same share among a 5% sample of tested windows (calls_profile.tsv); black line: most strongly bound intronic decile (signature_deciles.tsv).
# 5. Colour = input resolution; marker = dataset.
fig.savefig("fig4_real_calls.pdf")
check_figure(fig, "fig4_real_calls.pdf", final_width_in=7.0, min_pt=7)
plt.close(fig)

# ---- step 3 ----
apply_figure_style(sizes=(8, 7, 7)); plt.rcParams["pdf.fonttype"] = 42
fig, AX = plt.subplots(4, 2, figsize=(7.0, 6.4), gridspec_kw=dict(wspace=0.06, hspace=0.95, height_ratios=[2, 4, 2, 2]))
for r, rows in rowsets.items():
    for c, lev in enumerate(["feature", "window"]):
        a = AX[r, c]; a.set_ylim(-0.6, len(rows) - 0.4); a.set_xlim(-0.6, 21); a.set_xticks([0, 5, 10, 15, 20])
        a.set_yticks(range(len(rows))[::-1]); a.set_yticklabels(rows if c == 0 else [])
        if c == 1: a.tick_params(axis="y", length=0)
        if r == 0: a.set_title("Exons and introns" if lev == "feature" else "Windows", loc="center", pad=4)
        if r == 3: a.set_xlabel("Shifted more than 2-fold (%)")
        if r > 0: a.axvline(1, color="#6B6B6B", ls="--", lw=0.8, zorder=0)
for c, lev in enumerate(["feature", "window"]):
    a = AX[0, c]
    for i, sc in enumerate(rowsets[0]):
        yy = 1 - i; t, sc_v, ed = VAL[(sc, lev)]
        a.plot([t, t], [yy - 0.32, yy + 0.32], color="#333333", ls="--", lw=1)
        if sc_v is not None: a.scatter(sc_v, yy, s=22, color="#333333", zorder=3)
        if ed is not None: a.scatter(ed, yy, s=24, facecolor="white", edgecolor="#333333", marker="s", zorder=3, linewidth=1)
        miss = [n for n, v in [("shift-check", sc_v), ("edgeR-based", ed)] if v is None]
        if miss: a.text(9, yy, " and ".join(miss) + ": not recorded", ha="left", va="center", fontsize=7, color="#6B6B6B")
AX[0, 1].legend(handles=[Line2D([], [], marker="o", ls="", color="#333333", label="shift-check"),
    Line2D([], [], marker="s", ls="", mfc="white", mec="#333333", label="edgeR-based"),
    Line2D([], [], ls="--", color="#333333", label="truth")], loc="upper right", bbox_to_anchor=(1.0, 1.05), handlelength=1.4, borderaxespad=0, labelspacing=0.25)
for c, lev in enumerate(["feature", "window"]):
    v = [sh[("C1_real", lev)], sh[("C1_mock", lev)], sh[("C2_real", lev)], sh[("C2_mock", lev)]]
    AX[1, c].scatter(v, [3, 2, 1, 0], s=22, color=["#333333", "#9E9E9E"] * 2, zorder=3)
    a = AX[2, c]; rng = np.random.default_rng(1)
    for yy, g in [(1, "pair"), (0, "same")]:
        vv = enc[(enc.g == g) & (enc.level == lev)].gt1.values * 100
        a.scatter(vv, yy + rng.uniform(-0.2, 0.2, len(vv)), s=10, color="#333333", alpha=0.6, lw=0, zorder=3)
        a.plot([np.median(vv)] * 2, [yy - 0.32, yy + 0.32], color="#000000", lw=1.8, zorder=4)
    AX[3, c].scatter([LP["real"][lev]["frac_abs_gt_1"] * 100, LP["mock"][lev]["frac_abs_gt_1"] * 100], [1, 0], s=22, color=["#333333", "#9E9E9E"], zorder=3)
for r, (h, p) in enumerate(zip(heads, "ABCD")):
    yh = 1.55 if r == 0 else 1.12
    AX[r, 0].text(-0.55, yh, p, transform=AX[r, 0].transAxes, fontsize=9, fontweight="bold", va="bottom")
    AX[r, 0].text(-0.48, yh, h, transform=AX[r, 0].transAxes, fontsize=8, va="bottom")
# Shows: Figure 2, input share shifts: dot plots of % of exons/introns and windows shifting >2-fold. PUF60 cell lines 15.8% and 5.9% of features; ENCODE cross-line medians 5.8% and 9.5%; L140P 5.2% and 1.0%.
# Changed: legend inside panel A, "not recorded" notes moved off the data, ticks every 5%.
# Methods: fig2_input_shifts.pdf
# 1. Shift rates are shift-check's P(|theta| > 1 log2), times 100, from the result tables of the 0.2.0 bundle.
# 2. Panel A plots the validation values as recorded in the manuscript text; the validation run's own table was not kept, so values it did not record are marked.
# 3. Panel B: PUF60 cell-line contrasts and replicate mocks (semisyn/shift_summary_py.tsv).
# 4. Panel C: 15 K562-vs-HepG2 and 14 same-line designs (encode_shift_all.tsv); points jittered vertically, thick tick = median.
# 5. Panel D: wild type vs L140P and its mock (puf60_l140p/shift_summary_*.json). Dashed line at 1% in B-D.
fig.savefig("fig2_input_shifts.pdf")
check_figure(fig, "fig2_input_shifts.pdf", final_width_in=7.0, min_pt=7)
plt.close(fig)

# ---- step 4 ----
import re
# re-run the Fig 2 cell with shorter notes
for t in AX[0, 0].texts: pass
apply_figure_style(sizes=(8, 7, 7)); plt.rcParams["pdf.fonttype"] = 42
fig, AX = plt.subplots(4, 2, figsize=(7.0, 6.4), gridspec_kw=dict(wspace=0.06, hspace=0.95, height_ratios=[2, 4, 2, 2]))
for r, rows in rowsets.items():
    for c, lev in enumerate(["feature", "window"]):
        a = AX[r, c]; a.set_ylim(-0.6, len(rows) - 0.4); a.set_xlim(-0.6, 21); a.set_xticks([0, 5, 10, 15, 20])
        a.set_yticks(range(len(rows))[::-1]); a.set_yticklabels(rows if c == 0 else [])
        if c == 1: a.tick_params(axis="y", length=0)
        if r == 0: a.set_title("Exons and introns" if lev == "feature" else "Windows", loc="center", pad=4)
        if r == 3: a.set_xlabel("Shifted more than 2-fold (%)")
        if r > 0: a.axvline(1, color="#6B6B6B", ls="--", lw=0.8, zorder=0)
for c, lev in enumerate(["feature", "window"]):
    a = AX[0, c]
    for i, sc in enumerate(rowsets[0]):
        yy = 1 - i; t, sc_v, ed = VAL[(sc, lev)]
        a.plot([t, t], [yy - 0.32, yy + 0.32], color="#333333", ls="--", lw=1)
        if sc_v is not None: a.scatter(sc_v, yy, s=22, color="#333333", zorder=3)
        if ed is not None: a.scatter(ed, yy, s=24, facecolor="white", edgecolor="#333333", marker="s", zorder=3, linewidth=1)
        if sc_v is None and ed is None: a.text(9, yy, "estimates not recorded", ha="left", va="center", fontsize=7, color="#6B6B6B")
        elif ed is None: a.text(9, yy, "edgeR-based: not recorded", ha="left", va="center", fontsize=7, color="#6B6B6B")
AX[0, 1].legend(handles=[Line2D([], [], marker="o", ls="", color="#333333", label="shift-check"),
    Line2D([], [], marker="s", ls="", mfc="white", mec="#333333", label="edgeR-based"),
    Line2D([], [], ls="--", color="#333333", label="truth")], loc="upper right", bbox_to_anchor=(1.0, 1.05), handlelength=1.4, borderaxespad=0, labelspacing=0.25)
for c, lev in enumerate(["feature", "window"]):
    v = [sh[("C1_real", lev)], sh[("C1_mock", lev)], sh[("C2_real", lev)], sh[("C2_mock", lev)]]
    AX[1, c].scatter(v, [3, 2, 1, 0], s=22, color=["#333333", "#9E9E9E"] * 2, zorder=3)
    a = AX[2, c]; rng = np.random.default_rng(1)
    for yy, g in [(1, "pair"), (0, "same")]:
        vv = enc[(enc.g == g) & (enc.level == lev)].gt1.values * 100
        a.scatter(vv, yy + rng.uniform(-0.2, 0.2, len(vv)), s=10, color="#333333", alpha=0.6, lw=0, zorder=3)
        a.plot([np.median(vv)] * 2, [yy - 0.32, yy + 0.32], color="#000000", lw=1.8, zorder=4)
    AX[3, c].scatter([LP["real"][lev]["frac_abs_gt_1"] * 100, LP["mock"][lev]["frac_abs_gt_1"] * 100], [1, 0], s=22, color=["#333333", "#9E9E9E"], zorder=3)
for r, (h, p) in enumerate(zip(heads, "ABCD")):
    yh = 1.55 if r == 0 else 1.12
    AX[r, 0].text(-0.55, yh, p, transform=AX[r, 0].transAxes, fontsize=9, fontweight="bold", va="bottom")
    AX[r, 0].text(-0.48, yh, h, transform=AX[r, 0].transAxes, fontsize=8, va="bottom")
# Shows: Figure 2, input share shifts: dot plots of % of exons/introns and windows shifting >2-fold. PUF60 cell lines 15.8% and 5.9% of features; ENCODE cross-line medians 5.8% and 9.5%; L140P 5.2% and 1.0%.
# Changed: shorter "not recorded" notes in panel A so they stay inside their axes.
# Methods: fig2_input_shifts.pdf
# 1. Shift rates are shift-check's P(|theta| > 1 log2), times 100, from the result tables of the 0.2.0 bundle.
# 2. Panel A plots the validation values as recorded in the manuscript text; the validation run's own table was not kept, so values it did not record are marked.
# 3. Panel B: PUF60 cell-line contrasts and replicate mocks (semisyn/shift_summary_py.tsv).
# 4. Panel C: 15 K562-vs-HepG2 and 14 same-line designs (encode_shift_all.tsv); points jittered vertically, thick tick = median.
# 5. Panel D: wild type vs L140P and its mock (puf60_l140p/shift_summary_*.json). Dashed line at 1% in B-D.
fig.savefig("fig2_input_shifts.pdf")
check_figure(fig, "fig2_input_shifts.pdf", final_width_in=7.0, min_pt=7)
plt.close(fig)

# ---- step 5 ----
import sys, matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch
# ---------------- Figure 5 (from the repo script, saved as PDF) ----------------
sys.argv = ["fig5.py", str(ROOT), "fig5_independent_evidence.pdf"]
g5 = {"__name__": "fig5"}
plt.rcParams["pdf.fonttype"] = 42
# Shows: Figure 5, independent evidence: dot plots of calls, AUROC and shifted-feature share per method for PUF60 L140P, DDX42 and U2AF1 S34F. U2AF1 AUROC 0.57-0.59 with coarser input vs 0.53-0.56 window-level.
# Methods: fig5_independent_evidence.pdf
# 1. Drawn by benchmark/perturbations/fig5.py (repo v0.3.0, panel letters upper case for NAR) from the result tables in results/.
# 2. Calls at BH 0.05; AUROC with 95% bootstrap intervals; dashed lines are untested enrichment changes or tested-window baselines.
# 3. Symmetric-log axis for calls, so zero calls sit at 0.
exec(open(str(ROOT / "benchmark/perturbations/fig5.py")).read(), g5)
check_figure(g5["fig"], "fig5_independent_evidence.pdf", final_width_in=7.0, min_pt=7)
plt.close(g5["fig"])

# ---------------- Figure 1 (schematic) ----------------
apply_figure_style(sizes=(8, 7, 7)); plt.rcParams["pdf.fonttype"] = 42
BLUE = "#0072B2"
fig = plt.figure(figsize=(7.0, 4.6))
gA = fig.add_axes([0.02, 0.42, 0.60, 0.52]); gA.set_xlim(0, 100); gA.set_ylim(0, 60); gA.axis("off")
bA = fig.add_axes([0.71, 0.47, 0.27, 0.40])
gB = fig.add_axes([0.02, 0.0, 0.96, 0.33]); gB.set_xlim(0, 100); gB.set_ylim(0, 30); gB.axis("off")
# toy counts (illustration only)
T = {"Condition 1": dict(ip=40, win=20, exon=60, gene=300), "Condition 2": dict(ip=10, win=5, exon=45, gene=285)}
def gene_model(y0, used):
    gA.plot([4, 96], [y0, y0], color="#333333", lw=1, zorder=1)                     # introns
    for x0, w in [(4, 12), (50, 14), (84, 12)]:
        gA.add_patch(Rectangle((x0, y0 - 2.2), w, 4.4, fc="#BDBDBD", ec="#333333", lw=0.8, zorder=2))
    gA.add_patch(Rectangle((40, y0 - 2.2), 10, 4.4, fc="#BDBDBD" if used else "white", ec="#333333", lw=0.8,
                           ls="-" if used else (0, (2, 1.5)), zorder=2))           # alternative exon extension
    gA.add_patch(Rectangle((42, y0 - 3.2), 6, 6.4, fc="none", ec=BLUE, lw=1.6, zorder=3))   # the window
y1, y2 = 40, 16
for (cond, d), y0, used in [(list(T.items())[0], y1, True), (list(T.items())[1], y2, False)]:
    gene_model(y0, used)
    gA.text(0, y0 + 9.5, cond, fontsize=8, ha="left", va="bottom", fontweight="bold")
    gA.text(45, y0 + 4.2, f"IP {d['ip']}", ha="center", va="bottom", fontsize=7, color=BLUE)
    gA.text(45, y0 - 4.2, f"input {d['win']}", ha="center", va="top", fontsize=7, color=BLUE)
    gA.text(97, y0 + 4.2, f"exon input {d['exon']}   gene input {d['gene']}", ha="right", va="bottom", fontsize=7, color="#333333")
gA.annotate("window", xy=(48.3, y1 + 1), xytext=(58, y1 + 10), fontsize=7, color=BLUE, arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.8))
gA.text(40, y2 - 10.5, "alternative 3′ splice site not used: the window’s share of\nexon and gene input falls; IP/input per RNA is unchanged",
        fontsize=7, ha="left", va="top", color="#333333")
import numpy as np
c1, c2 = T["Condition 1"], T["Condition 2"]
dIP = np.log2(c2["ip"] / c1["ip"])
delta = {lev: dIP - np.log2(c2[k] / c1[k]) for lev, k in [("window", "win"), ("exon/intron", "exon"), ("gene", "gene")]}
print({k: round(v, 2) for k, v in delta.items()})
cols = {"window": BLUE, "exon/intron": "#E69F00", "gene": "#CC79A7"}
bA.barh(range(3)[::-1], list(delta.values()), color=[cols[k] for k in delta], height=0.55)
bA.axvline(0, color="#333333", lw=0.8)
bA.set_yticks(range(3)[::-1]); bA.set_yticklabels([f"{k} input" for k in delta])
for yy, v in zip(range(3)[::-1], delta.values()):
    bA.text(v - 0.08 if v < -0.05 else 0.08, yy, f"{v:+.1f}" if abs(v) > 0.05 else "0", va="center", ha="right" if v < -0.05 else "left", fontsize=7)
bA.set_xlim(-2.6, 0.6); bA.set_xlabel("Estimated binding change, δ (log₂)")
bA.set_title("Only window input reads no change", fontsize=8)
# Panel B: four evaluation settings
boxes = [("Simulation", "10 settings", "planted binding changes"),
         ("Semi-synthetic", "real PUF60 counts\n4 shift rates × 3 seeds", "planted changes and\nplanted input shifts"),
         ("Real data, no truth", "NONO; two PUF60\ncell-line contrasts", "balanced mocks;\nPUF60 binding signature"),
         ("Real data, independent\nevidence", "PUF60 wild type vs L140P;\nDDX42; U2AF1 S34F", "RNA-seq splicing changes\nor 3′ splice-site sequence")]
for i, (t, d, ev) in enumerate(boxes):
    x0 = 1 + i * 24.8
    gB.add_patch(FancyBboxPatch((x0, 1), 23, 23, boxstyle="round,pad=0,rounding_size=1.2", fc="#F4F4F4", ec="#9E9E9E", lw=0.8))
    gB.text(x0 + 1.2, 22.5, t, fontsize=8, fontweight="bold", va="top")
    gB.text(x0 + 1.2, 15.2, d, fontsize=7, va="top")
    gB.text(x0 + 1.2, 7.8, "Truth: " + ev, fontsize=7, va="top", color="#333333")
gB.annotate("", xy=(99, 27), xytext=(1, 27), arrowprops=dict(arrowstyle="->", color="#6B6B6B", lw=0.8))
gB.text(50, 28.2, "closer to real data", fontsize=7, ha="center", va="bottom", color="#6B6B6B")
fig.text(0.0, 0.985, "A", fontsize=9, fontweight="bold", va="top"); fig.text(0.03, 0.985, "Input resolution decides what counts as a binding change", fontsize=8, va="top")
fig.text(0.0, 0.385, "B", fontsize=9, fontweight="bold", va="top"); fig.text(0.03, 0.385, "Four evaluation settings", fontsize=8, va="top")
# Shows: Figure 1, schematic: a window in an alternatively spliced exon region with toy IP and input counts in two conditions, and the binding change each input resolution infers (window 0, exon/intron -1.6, gene -1.9); four evaluation settings.
# Methods: fig1_design.pdf
# 1. Schematic with toy counts chosen for illustration, not data: binding per RNA held constant, the window's region not spliced in under condition 2.
# 2. delta = log2 IP change minus log2 input change, with input taken from the window, its exon, or its gene.
# 3. Panel B lists the study's four evaluation settings and the truth each one uses.
fig.savefig("fig1_design.pdf")
check_figure(fig, "fig1_design.pdf", final_width_in=7.0, min_pt=7)
plt.close(fig)

# ---- step 6 ----
apply_figure_style(sizes=(8, 7, 7)); plt.rcParams["pdf.fonttype"] = 42
fig = plt.figure(figsize=(7.0, 4.6))
gA = fig.add_axes([0.02, 0.42, 0.56, 0.52]); gA.set_xlim(0, 100); gA.set_ylim(0, 60); gA.axis("off")
bA = fig.add_axes([0.76, 0.47, 0.22, 0.40])
gB = fig.add_axes([0.02, 0.0, 0.96, 0.33]); gB.set_xlim(0, 100); gB.set_ylim(0, 30); gB.axis("off")
for (cond, d), y0, used in [(list(T.items())[0], y1, True), (list(T.items())[1], y2, False)]:
    gene_model(y0, used)
    gA.text(0, y0 + 9.5, cond, fontsize=8, ha="left", va="bottom", fontweight="bold")
    gA.text(45, y0 + 4.2, f"IP {d['ip']}", ha="center", va="bottom", fontsize=7, color=BLUE)
    gA.text(45, y0 - 4.2, f"input {d['win']}", ha="center", va="top", fontsize=7, color=BLUE)
    gA.text(96, y0 + 4.2, f"exon input {d['exon']}\ngene input {d['gene']}", ha="right", va="bottom", fontsize=7, color="#333333")
gA.annotate("window", xy=(48.3, y1 + 1), xytext=(60, y1 + 12), fontsize=7, color=BLUE, arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.8))
gA.text(4, y2 - 10.5, "Condition 2 does not use the alternative 3′ splice site (dashed): the window’s\nshare of exon and gene input falls, while IP/input per RNA is unchanged",
        fontsize=7, ha="left", va="top", color="#333333")
bA.barh(range(3)[::-1], list(delta.values()), color=[cols[k] for k in delta], height=0.55)
bA.axvline(0, color="#333333", lw=0.8)
bA.set_yticks(range(3)[::-1]); bA.set_yticklabels(["window\ninput", "exon/intron\ninput", "gene\ninput"])
for yy, v in zip(range(3)[::-1], delta.values()):
    bA.text(v - 0.08 if v < -0.05 else 0.08, yy, f"{v:+.1f}".replace("-", "−") if abs(v) > 0.05 else "0", va="center", ha="right" if v < -0.05 else "left", fontsize=7)
bA.set_xlim(-2.6, 0.6); bA.set_xlabel("Estimated binding\nchange, δ (log₂)")
bA.set_title("Only window input\nreads no change", fontsize=8)
boxes = [("Simulation", "10 settings", "Truth: planted\nbinding changes"),
         ("Semi-synthetic", "real PUF60 counts,\n4 shift rates × 3 seeds", "Truth: planted changes\nand input shifts"),
         ("Real data, no truth", "NONO; two PUF60\ncell-line contrasts", "Checks: balanced mocks,\nPUF60 binding signature"),
         ("Independent evidence", "PUF60 wild type vs L140P;\nDDX42; U2AF1 S34F", "Truth: RNA-seq splicing\nor 3′ splice-site sequence")]
for i, (t, d, ev) in enumerate(boxes):
    x0 = 1 + i * 24.8
    gB.add_patch(FancyBboxPatch((x0, 1), 23, 23, boxstyle="round,pad=0,rounding_size=1.2", fc="#F4F4F4", ec="#9E9E9E", lw=0.8))
    gB.text(x0 + 1.2, 22.5, t, fontsize=8, fontweight="bold", va="top")
    gB.text(x0 + 1.2, 17.0, d, fontsize=7, va="top")
    gB.text(x0 + 1.2, 8.8, ev, fontsize=7, va="top", color="#333333")
gB.annotate("", xy=(99, 27), xytext=(1, 27), arrowprops=dict(arrowstyle="->", color="#6B6B6B", lw=0.8))
gB.text(50, 28.2, "closer to real data", fontsize=7, ha="center", va="bottom", color="#6B6B6B")
fig.text(0.0, 0.985, "A", fontsize=9, fontweight="bold", va="top"); fig.text(0.03, 0.985, "Input resolution decides what counts as a binding change", fontsize=8, va="top")
fig.text(0.0, 0.385, "B", fontsize=9, fontweight="bold", va="top"); fig.text(0.03, 0.385, "Four evaluation settings", fontsize=8, va="top")
# Shows: Figure 1, schematic: a window in an alternatively spliced exon region with toy IP and input counts in two conditions, and the binding change each input resolution infers (window 0, exon/intron -1.6, gene -1.9); four evaluation settings.
# Changed: labels rearranged so nothing collides; box texts wrapped inside their boxes.
# Methods: fig1_design.pdf
# 1. Schematic with toy counts chosen for illustration, not data: binding per RNA held constant, the window's region not spliced in under condition 2.
# 2. delta = log2 IP change minus log2 input change, with input taken from the window, its exon, or its gene.
# 3. Panel B lists the study's four evaluation settings and the truth each one uses.
fig.savefig("fig1_design.pdf")
check_figure(fig, "fig1_design.pdf", final_width_in=7.0, min_pt=7)
plt.close(fig)

# ---- step 7 ----
import pandas as pd, subprocess, sys, os
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 300)
R = str(ROOT / "results") + "/"
ss = pd.read_csv(R + "summary/simulation_summary.tsv", sep="\t")
print(ss.method.unique()); print(ss.scenario.unique())
print(ss[["scenario", "method", "auprc_mean", "fdp_0.1_mean", "tpr_0.1_mean", "calls_0.1_mean", "fp_0.1_mean", "any_fp_0.05_mean"]].round(3).to_string())
sc = pd.read_csv(R + "scaling/scaling.tsv", sep="\t"); print(sc.round(2).to_string())
print(pd.read_csv(R + "encode/encode_shift_pooled.tsv", sep="\t").round(4).to_string())
print(pd.read_csv(R + "puf60/centre_sensitivity.tsv", sep="\t").to_string())
dv = pd.read_csv(R + "semisyn/semisyn_decoyrate_all_v2.tsv", sep="\t")
print(dv[dv.rate == "4/2%"].groupby("method")[["fcr_feature_decoy", "fcr_window_decoy", "fcr_expr_change", "fcr_clean_null", "fdp_0.1", "calls_0.1"]].mean().round(4))
os.makedirs(NONO_DIR, exist_ok=True)
print(subprocess.run([sys.executable, str(ROOT / "benchmark/real/prepare_nono.py"), FLIPPER, NONO_DIR], capture_output=True, text=True))

# ---- step 8 ----
import os, json, numpy as np, pandas as pd, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
R = str(ROOT / "results") + "/"
apply_figure_style(sizes=(8, 7, 7)); plt.rcParams["pdf.fonttype"] = 42
LAB = {"dart": "CLIP-DART v0.1", "dart_robust_t_indep": "CLIP-DART v0.2", "dart_indep": "CLIP-DART, no covariance term",
       "dart_wprior": "CLIP-DART, window-level prior", "dart_gene": "CLIP-DART, gene input only", "dart_window": "CLIP-DART, window input only",
       "dart_deseq2eb": "CLIP-DART, DESeq2-style EB", "deseq2_int": "DESeq2 interaction (window)", "deseq2_int_paired": "DESeq2 paired (window)",
       "deseq2_ip": "DESeq2, IP only", "dewseq": "DEWSeq (window)", "edger_int": "edgeR (window)", "edger_ip": "edgeR, IP only",
       "flipper_INf": "Flipper INf (feature)", "flipper_INg": "Flipper INg (gene)", "nbglm_window": "NB GLM (window)",
       "nbglm_feature": "NB GLM (feature)", "nbglm_gene": "NB GLM (gene)"}
MAIN = ["dewseq", "deseq2_int_paired", "edger_int", "nbglm_window", "nbglm_feature", "flipper_INf", "nbglm_gene", "flipper_INg", "dart", "dart_robust_t_indep"]
RES = {"window": "#0072B2", "feature": "#E69F00", "gene": "#CC79A7", "adaptive": "#4D4D4D", "IP only": "#9E9E9E"}
def res_of(k):
    l = LAB[k]
    return "adaptive" if "CLIP" in l else "IP only" if "IP only" in l else l.split("(")[1].rstrip(")")
SC = {"baseline_n3": "Baseline\n(n = 3)", "n2": "n = 2", "n4": "n = 4", "no_isoform_shift": "No input\nshifts",
      "high_isoform_shift": "Many input\nshifts", "lognormal_outliers": "Lognormal,\noutliers", "no_shared_lysate": "No shared\nlysate",
      "null_baseline_n3": "Global null\n(n = 3)", "null_n2": "Global null\n(n = 2)", "null_high_isoform": "Global null,\nmany shifts"}
os.makedirs("supplementary", exist_ok=True)

# ---------------- S1 runtime and memory ----------------
sc = pd.read_csv(R + "scaling/scaling.tsv", sep="\t")
sc = sc[sc.method.isin(LAB)]
fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.2), gridspec_kw=dict(wspace=0.35))
mk = dict(zip(sorted(sc.method.unique()), "osD^vP*Xhp<>"))
for m, d in sc.groupby("method"):
    d = d.sort_values("n_tested")
    for a, col in zip(ax, ["wall", "maxrss_mb"]):
        a.plot(d.n_tested, d[col], marker=mk[m], ms=4, lw=1, color=RES[res_of(m)], label=LAB[m], mfc="white" if "IP only" in LAB[m] or "Flipper" in LAB[m] else RES[res_of(m)])
for a, yl, t in zip(ax, ["Wall-clock time (s)", "Peak memory (MB)"], ["Runtime grows linearly with windows", "Memory stays below 1.3 GB"]):
    a.set_xscale("log"); a.set_xticks([5450, 20357, 83009]); a.set_xticklabels(["5,450", "20,357", "83,009"]); a.minorticks_off()
    a.set_xlabel("Tested windows"); a.set_ylabel(yl); a.set_title(t)
ax[0].set_yscale("log"); ax[0].set_yticks([3, 10, 30]); ax[0].set_yticklabels(["3", "10", "30"])
fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.24))
panel_letter(ax[0], "A", case="upper"); panel_letter(ax[1], "B", case="upper")
# Shows: Supplementary Figure S1: line plots of wall-clock time and peak memory against tested windows (5,450, 20,357, 83,009) per method. At 83,009 windows time 19-52 s, memory 540-1,212 MB.
# Methods: supplementary/FigS1_runtime_memory.pdf
# 1. Each method ran alone on one core on NONO-derived datasets of three sizes (results/scaling/scaling.tsv).
# 2. Wall-clock time includes start-up; peak memory is the process's maximum resident set size.
# 3. Log axes; colour = input resolution, grey = IP-only tests.
fig.savefig("supplementary/FigS1_runtime_memory.pdf"); check_figure(fig, "supplementary/FigS1_runtime_memory.pdf", final_width_in=7.0, min_pt=7); plt.close(fig)

# ---------------- S2 simulation ----------------
ss = pd.read_csv(R + "summary/simulation_summary.tsv", sep="\t")
alt = [s for s in SC if not s.startswith("null")]; nul = [s for s in SC if s.startswith("null")]
morder = ["dewseq", "deseq2_int", "deseq2_int_paired", "edger_int", "flipper_INf", "flipper_INg", "deseq2_ip", "edger_ip",
          "dart", "dart_indep", "dart_wprior", "dart_gene", "dart_window", "dart_deseq2eb"]
def heat(a, col, scen, cmap, vmax, fmt, title, center=None):
    M = ss.pivot(index="method", columns="scenario", values=col).reindex(index=morder, columns=scen)
    im = a.imshow(M.values, cmap=cmap, vmin=0, vmax=vmax, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.values[i, j]
            a.text(j, i, fmt(v), ha="center", va="center", fontsize=7, color="white" if v > 0.6 * vmax else "black")
    a.set_xticks(range(len(scen))); a.set_xticklabels([SC[s] for s in scen], fontsize=7)
    a.set_yticks(range(len(morder))); a.set_yticklabels([LAB[m] for m in morder]); a.set_title(title)
    a.tick_params(length=0)
    for s in a.spines.values(): s.set_visible(False)
    return M
fig, ax = plt.subplots(2, 2, figsize=(7.2, 8.6), gridspec_kw=dict(wspace=0.08, hspace=0.32, width_ratios=[7, 3.2]))
heat(ax[0, 0], "auprc_mean", alt, "Greys", 0.8, lambda v: f"{v:.2f}", "AUPRC (higher is better)")
heat(ax[1, 0], "fdp_0.1_mean", alt, "Greys", 1.0, lambda v: f"{v:.2f}", "FDP at BH 0.10 (target 0.10)")
heat(ax[0, 1], "tpr_0.1_mean", ["baseline_n3", "n2", "n4"], "Greys", 0.5, lambda v: f"{v:.2f}", "TPR at BH 0.10")
M = heat(ax[1, 1], "calls_0.1_mean", nul, "Greys", 600, lambda v: f"{v:.0f}" if v >= 10 else f"{v:.1f}", "False calls,\nglobal null (BH 0.10)")
for a in [ax[0, 1], ax[1, 1]]: a.set_yticklabels([])
panel_letter(ax[0, 0], "A", case="upper", dx=-0.45); panel_letter(ax[0, 1], "B", case="upper", dx=-0.05)
panel_letter(ax[1, 0], "C", case="upper", dx=-0.45); panel_letter(ax[1, 1], "D", case="upper", dx=-0.05)
# Shows: Supplementary Figure S2: heatmaps of AUPRC, FDP and TPR per method and simulation setting, and false calls in global nulls. Baseline AUPRC 0.48 for CLIP-DART v0.1 and 0.38 for Flipper INg.
# Methods: supplementary/FigS2_simulation.pdf
# 1. Means over replicate simulations per setting (results/summary/simulation_summary.tsv).
# 2. FDP and TPR at Benjamini-Hochberg 0.10; AUPRC over all tested windows.
# 3. Global-null settings plant no binding change, so every call is false (mean calls at BH 0.10).
# 4. Values printed in each cell; grey scale from 0.
fig.savefig("supplementary/FigS2_simulation.pdf"); check_figure(fig, "supplementary/FigS2_simulation.pdf", final_width_in=7.2, min_pt=7); plt.close(fig)
print(ss.query("scenario=='baseline_n3'").set_index("method").auprc_mean.round(3).to_dict())
print(ss[ss.scenario.isin(nul)].pivot(index="method", columns="scenario", values="calls_0.1_mean").round(1))

# ---- step 9 ----
fig, ax = plt.subplots(2, 2, figsize=(7.2, 9.0), gridspec_kw=dict(wspace=0.08, hspace=0.42, width_ratios=[7, 3.2]))
heat(ax[0, 0], "auprc_mean", alt, "Greys", 0.8, lambda v: f"{v:.2f}", "AUPRC (higher is better)")
heat(ax[1, 0], "fdp_0.1_mean", alt, "Greys", 1.0, lambda v: f"{v:.2f}", "FDP at BH 0.10 (target 0.10)")
heat(ax[0, 1], "tpr_0.1_mean", ["baseline_n3", "n2", "n4"], "Greys", 0.5, lambda v: f"{v:.2f}", "TPR at BH 0.10")
heat(ax[1, 1], "calls_0.1_mean", nul, "Greys", 600, lambda v: f"{v:.0f}" if v >= 10 else f"{v:.1f}", "False calls in\nglobal nulls")
for a in ax.flat:
    plt.setp(a.get_xticklabels(), rotation=45, ha="right", rotation_mode="anchor")
for a in [ax[0, 1], ax[1, 1]]: a.set_yticklabels([])
for a, l in zip(ax.flat, "ABCD"):
    a.text(-0.02 if l in "BD" else -0.62, 1.03, l, transform=a.transAxes, fontsize=9, fontweight="bold", ha="right", va="bottom")
# Shows: Supplementary Figure S2: heatmaps of AUPRC, FDP and TPR per method and simulation setting, and false calls in global nulls. Baseline AUPRC 0.48 for CLIP-DART v0.1 and 0.38 for Flipper INg; IP-only tests 126-558 false calls in nulls.
# Changed: rotated setting labels, panel letters clear of titles.
# Methods: supplementary/FigS2_simulation.pdf
# 1. Means over replicate simulations per setting (results/summary/simulation_summary.tsv).
# 2. FDP and TPR at Benjamini-Hochberg 0.10; AUPRC over all tested windows.
# 3. Global-null settings plant no binding change, so every call is false (mean calls at BH 0.10).
# 4. Values printed in each cell; grey scale from 0.
fig.savefig("supplementary/FigS2_simulation.pdf"); check_figure(fig, "supplementary/FigS2_simulation.pdf", final_width_in=7.2, min_pt=7); plt.close(fig)

# ---- step 10 ----
fig, ax = plt.subplots(2, 2, figsize=(6.25, 8.8), gridspec_kw=dict(wspace=0.08, hspace=0.42, width_ratios=[7, 3.2]))
heat(ax[0, 0], "auprc_mean", alt, "Greys", 0.8, lambda v: f"{v:.2f}", "AUPRC (higher is better)")
heat(ax[1, 0], "fdp_0.1_mean", alt, "Greys", 1.0, lambda v: f"{v:.2f}", "FDP at BH 0.10 (target 0.10)")
heat(ax[0, 1], "tpr_0.1_mean", ["baseline_n3", "n2", "n4"], "Greys", 0.5, lambda v: f"{v:.2f}", "TPR at BH 0.10")
heat(ax[1, 1], "calls_0.1_mean", nul, "Greys", 600, lambda v: f"{v:.0f}" if v >= 10 else f"{v:.1f}", "False calls in\nglobal nulls")
for a in ax.flat:
    plt.setp(a.get_xticklabels(), rotation=45, ha="right", rotation_mode="anchor")
for a in [ax[0, 1], ax[1, 1]]: a.set_yticklabels([])
for a, l in zip(ax.flat, "ABCD"):
    a.text(-0.02 if l in "BD" else -0.7, 1.03, l, transform=a.transAxes, fontsize=9, fontweight="bold", ha="right", va="bottom")
# Shows: Supplementary Figure S2: heatmaps of AUPRC, FDP and TPR per method and simulation setting, and false calls in global nulls. Baseline AUPRC 0.48 for CLIP-DART v0.1 and 0.38 for Flipper INg; IP-only tests 126-558 false calls in nulls.
# Changed: narrower canvas so the saved width is a page width and text stays 7 pt.
# Methods: supplementary/FigS2_simulation.pdf
# 1. Means over replicate simulations per setting (results/summary/simulation_summary.tsv).
# 2. FDP and TPR at Benjamini-Hochberg 0.10; AUPRC over all tested windows.
# 3. Global-null settings plant no binding change, so every call is false (mean calls at BH 0.10).
# 4. Values printed in each cell; grey scale from 0.
fig.savefig("supplementary/FigS2_simulation.pdf"); check_figure(fig, "supplementary/FigS2_simulation.pdf", final_width_in=7.2, min_pt=7); plt.close(fig)

# ---- step 11 ----
from matplotlib.ticker import NullFormatter, FixedLocator
apply_figure_style(sizes=(8, 7, 7)); plt.rcParams["pdf.fonttype"] = 42
# ---------- S1 redraw with clean log ticks ----------
fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.2), gridspec_kw=dict(wspace=0.35))
for m, d in sc.groupby("method"):
    d = d.sort_values("n_tested")
    for a, col in zip(ax, ["wall", "maxrss_mb"]):
        a.plot(d.n_tested, d[col], marker=mk[m], ms=4, lw=1, color=RES[res_of(m)], label=LAB[m], mfc="white" if "IP only" in LAB[m] or "Flipper" in LAB[m] else RES[res_of(m)])
for a, yl, t in zip(ax, ["Wall-clock time (s)", "Peak memory (MB)"], ["Runtime at three dataset sizes", "Peak memory at three dataset sizes"]):
    a.set_xscale("log"); a.xaxis.set_major_locator(FixedLocator([5450, 20357, 83009])); a.set_xticklabels(["5,450", "20,357", "83,009"]); a.xaxis.set_minor_formatter(NullFormatter()); a.xaxis.set_minor_locator(FixedLocator([]))
    a.set_xlabel("Tested windows"); a.set_ylabel(yl); a.set_title(t)
ax[0].set_yscale("log"); ax[0].yaxis.set_major_locator(FixedLocator([3, 10, 30, 60])); ax[0].set_yticklabels(["3", "10", "30", "60"]); ax[0].yaxis.set_minor_formatter(NullFormatter())
fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.24))
panel_letter(ax[0], "A", case="upper"); panel_letter(ax[1], "B", case="upper")
# Shows: Supplementary Figure S1: line plots of wall-clock time and peak memory against tested windows (5,450, 20,357, 83,009) per method. At 83,009 windows time 19-52 s, memory 540-1,212 MB.
# Changed: plain log-axis tick labels; neutral titles.
# Methods: supplementary/FigS1_runtime_memory.pdf
# 1. Each method ran alone on one core on NONO-derived datasets of three sizes (results/scaling/scaling.tsv).
# 2. Wall-clock time includes start-up; peak memory is the process's maximum resident set size.
# 3. Log axes for time and windows; colour = input resolution, grey = IP-only tests.
fig.savefig("supplementary/FigS1_runtime_memory.pdf"); check_figure(fig, "supplementary/FigS1_runtime_memory.pdf", final_width_in=7.0, min_pt=7); plt.close(fig)

# ---------- S3 ENCODE pooled and per-design ----------
po = pd.read_csv(R + "encode/encode_shift_pooled.tsv", sep="\t").set_index(["name", "level"])
ea = pd.read_csv(R + "encode/encode_shift_all.tsv", sep="\t")
nulls = ea[ea.kind.str.startswith("null_")].copy()
fig, ax = plt.subplots(1, 3, figsize=(7.0, 3.3), gridspec_kw=dict(wspace=0.6, width_ratios=[1.1, 1.3, 1]))
a = ax[0]; designs = [("pooled_K562_vs_HepG2", "K562 vs HepG2\n(30 vs 30)"), ("pooled_null_K562", "K562 vs K562\n(15 vs 15)"), ("pooled_null_HepG2", "HepG2 vs HepG2\n(15 vs 15)")]
for i, (k, lab) in enumerate(designs):
    for j, (lev, col, h) in enumerate([("feature", "#333333", ""), ("window", "white", "")]):
        v = po.loc[(k, lev), "gt1"] * 100
        a.barh(2 - i + (0.18 if j == 0 else -0.18), v, height=0.34, color=col, edgecolor="#333333", lw=0.8, label=["exons and introns", "windows"][j] if i == 0 else None)
        a.text(v + 0.6, 2 - i + (0.18 if j == 0 else -0.18), f"{v:.1f}", va="center", fontsize=7)
a.set_yticks([2, 1, 0]); a.set_yticklabels([d[1] for d in designs]); a.set_xlim(0, 36); a.set_xlabel("Shifted > 2-fold (%)")
a.set_title("Pooled designs"); a.legend(loc="lower right", handlelength=1)
a = ax[1]
nulls["design"] = nulls.name.str.replace("null_", "")
for lev, mk_, fc in [("feature", "o", "#333333"), ("window", "s", "white")]:
    d = nulls[nulls.level == lev].sort_values("name")
    order_n = nulls[nulls.level == "window"].sort_values("gt1").name.tolist()
    a.scatter(d.set_index("name").loc[order_n].gt1 * 100, range(len(order_n)), marker=mk_, s=16, facecolor=fc, edgecolor="#333333", zorder=3, label=["exons and introns", "windows"][lev == "window"])
a.axvline(2, color="#6B6B6B", ls="--", lw=0.8)
a.set_yticks(range(len(order_n))); a.set_yticklabels([n.replace("null_", "").replace("_", " ") for n in order_n], fontsize=7)
a.set_xlabel("Shifted > 2-fold (%)"); a.set_title("Same-line 2-vs-2 designs"); a.legend(loc="lower right", handlelength=1)
a = ax[2]
pairs = ea[ea.kind == "pair"]
for i, (lev, lab) in enumerate([("feature", "Exons and introns"), ("window", "Windows")]):
    for j, (dd, mkr) in enumerate([(pairs, "o"), (nulls, "^")]):
        v = dd[dd.level == lev].median_se
        a.scatter(np.full(len(v), i + (j - 0.5) * 0.35) + np.random.default_rng(j).uniform(-0.07, 0.07, len(v)), v, s=10, marker=mkr, color="#333333", alpha=0.6, lw=0, label=["K562 vs HepG2", "same line"][j] if i == 0 else None)
    for k, (kk, _) in enumerate(designs):
        a.scatter(i + 0.42, po.loc[(kk, lev), "median_se"], marker="_", s=80, color="#000000", lw=1.5, label="pooled" if (i == 0 and k == 0) else None)
a.set_xticks([0, 1]); a.set_xticklabels(["Exons and\nintrons", "Windows"]); a.set_xlim(-0.6, 1.7)
a.set_ylabel("Median standard error (log₂)"); a.set_title("Precision"); a.set_ylim(0, None)
a.legend(loc="upper left", handlelength=1, fontsize=7)
for a, l in zip(ax, "ABC"): panel_letter(a, l, case="upper", dx=-0.1 if l == "C" else -0.55)
# Shows: Supplementary Figure S3: ENCODE inputs: pooled-design shift rates (cross-line 20.9% features, 29.7% windows; same-line 0.3-0.7%), per-design same-line rates, and median standard errors.
# Methods: supplementary/FigS3_encode_pooled.pdf
# 1. shift-check on ENCODE size-matched input libraries (results/encode/encode_shift_pooled.tsv, encode_shift_all.tsv).
# 2. Pooled designs: all 30 RBPs' inputs per cell line (cross-line) or split 15 vs 15 within a line.
# 3. Panel B: each same-line 2-vs-2 design, sorted by window rate; dashed line at 2%.
# 4. Panel C: median standard error of the per-part log-share change, per design; ticks = pooled designs.
fig.savefig("supplementary/FigS3_encode_pooled.pdf"); check_figure(fig, "supplementary/FigS3_encode_pooled.pdf", final_width_in=7.0, min_pt=7); plt.close(fig)
print((nulls[nulls.level == "window"].gt1 > 0.02).sum(), nulls[nulls.level == "window"].gt1.max())

# ---------- S4 decoy types ----------
dv = pd.read_csv(R + "semisyn/semisyn_decoyrate_all_v2.tsv", sep="\t")
D4 = dv[dv.rate == "4/2%"].groupby("method")[["fcr_feature_decoy", "fcr_window_decoy", "fcr_expr_change", "fcr_clean_null", "fdp_0.1"]].mean()
print(D4.loc[MAIN].round(4))
fig, ax = plt.subplots(1, 4, figsize=(7.0, 3.4), sharey=True, gridspec_kw=dict(wspace=0.12))
yy = np.arange(len(MAIN))[::-1]
for a, (col, t) in zip(ax, [("fcr_feature_decoy", "Shifted exon or intron"), ("fcr_window_decoy", "Shifted window"), ("fcr_expr_change", "Expression change only"), ("fcr_clean_null", "Unchanged")]):
    v = D4.loc[MAIN, col] * 100
    a.barh(yy, v, color=[RES[res_of(m)] for m in MAIN], height=0.6)
    for y_, x_ in zip(yy, v): a.text(x_ + 0.3, y_, f"{x_:.1f}" if x_ >= 0.05 else "0", va="center", fontsize=7)
    a.set_title(t, fontsize=8); a.set_xlim(0, max(4, v.max() * 1.35))
    for s in [5.5, 3.5, 1.5]: a.axhline(s, color="#E3E3E3", lw=0.6, zorder=0)
ax[0].set_yticks(yy); ax[0].set_yticklabels([LAB[m] for m in MAIN])
fig.supxlabel("False calls among windows of each decoy type (%, BH 0.10)", fontsize=7, y=-0.02)
for a, l in zip(ax, "ABCD"): panel_letter(a, l, case="upper", dx=-0.95 if l == "A" else -0.05)
# Shows: Supplementary Figure S4: bar charts of false-call rates by decoy type at 4%/2% planted shifts. Gene-level methods call 10.0-13.8% of shifted exons/introns; window-level methods 0%.
# Methods: supplementary/FigS4_decoy_types.pdf
# 1. Semi-synthetic PUF60 counts with 4% of features and 2% of windows given planted input-share shifts (decoys), 3 seeds.
# 2. For each decoy type, the share of those windows called at BH 0.10 (results/semisyn/semisyn_decoyrate_all_v2.tsv), mean over seeds.
# 3. Colour = input resolution.
fig.savefig("supplementary/FigS4_decoy_types.pdf"); check_figure(fig, "supplementary/FigS4_decoy_types.pdf", final_width_in=7.0, min_pt=7); plt.close(fig)

# ---- step 12 ----
apply_figure_style(sizes=(8, 7, 7)); plt.rcParams["pdf.fonttype"] = 42
fig = plt.figure(figsize=(7.0, 6.6))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.5], width_ratios=[1.3, 1], hspace=0.45, wspace=0.45)
a = fig.add_subplot(gs[0, 0])
for i, (k, lab) in enumerate(designs):
    for j, (lev, col) in enumerate([("feature", "#333333"), ("window", "white")]):
        v = po.loc[(k, lev), "gt1"] * 100
        a.barh(2 - i + (0.18 if j == 0 else -0.18), v, height=0.34, color=col, edgecolor="#333333", lw=0.8, label=["exons and introns", "windows"][j] if i == 0 else None)
        a.text(v + 0.6, 2 - i + (0.18 if j == 0 else -0.18), f"{v:.1f}", va="center", fontsize=7)
a.set_yticks([2, 1, 0]); a.set_yticklabels([d[1] for d in designs]); a.set_xlim(0, 36); a.set_xlabel("Shifted > 2-fold (%)")
a.set_title("Pooled designs"); a.legend(loc="lower right", handlelength=1); aA = a
a = fig.add_subplot(gs[0, 1])
for i, (lev, lab) in enumerate([("feature", "Exons and introns"), ("window", "Windows")]):
    for j, (dd, mkr) in enumerate([(pairs, "o"), (nulls, "^")]):
        v = dd[dd.level == lev].median_se
        a.scatter(np.full(len(v), i + (j - 0.5) * 0.35) + np.random.default_rng(j).uniform(-0.07, 0.07, len(v)), v, s=10, marker=mkr, color="#333333", alpha=0.6, lw=0, label=["K562 vs HepG2 2-vs-2", "same-line 2-vs-2"][j] if i == 0 else None)
    for k, (kk, _) in enumerate(designs):
        a.scatter(i + 0.42, po.loc[(kk, lev), "median_se"], marker="_", s=80, color="#000000", lw=1.5, label="pooled designs" if (i == 0 and k == 0) else None)
a.set_xticks([0, 1]); a.set_xticklabels(["Exons and\nintrons", "Windows"]); a.set_xlim(-0.6, 1.7); a.set_ylim(0, 1.25)
a.set_ylabel("Median standard error (log₂)"); a.set_title("Precision")
a.legend(loc="upper left", handlelength=1, fontsize=7, bbox_to_anchor=(0, 1.02)); aC = a
a = fig.add_subplot(gs[1, :])
order_n = nulls[nulls.level == "window"].sort_values("gt1").name.tolist()
for lev, mk_, fc in [("feature", "o", "#333333"), ("window", "s", "white")]:
    d = nulls[nulls.level == lev].set_index("name").loc[order_n]
    a.scatter(d.gt1 * 100, range(len(order_n)), marker=mk_, s=18, facecolor=fc, edgecolor="#333333", zorder=3, label=["exons and introns", "windows"][lev == "window"])
a.axvline(2, color="#6B6B6B", ls="--", lw=0.8)
a.set_yticks(range(len(order_n))); a.set_yticklabels([n.replace("null_", "").replace("_", " ") for n in order_n])
a.set_xlabel("Shifted > 2-fold (%)"); a.set_title("Same-line 2-vs-2 designs (6 of 14 above 2% of windows; dashed line, 2%)")
a.legend(loc="lower right", handlelength=1); a.set_xlim(-0.5, 21); aB = a
panel_letter(aA, "A", case="upper", dx=-0.42); panel_letter(aC, "B", case="upper", dx=-0.3); panel_letter(aB, "C", case="upper", dx=-0.42)
# Shows: Supplementary Figure S3: ENCODE inputs: pooled-design shift rates (cross-line 20.9% features, 29.7% windows; same-line 0.3-0.7%), median standard errors, and per-design same-line rates (6 of 14 above 2% of windows, maximum 19.8%).
# Changed: per-design panel given the full width so design names fit; panels reordered (precision is now B).
# Methods: supplementary/FigS3_encode_pooled.pdf
# 1. shift-check on ENCODE size-matched input libraries (results/encode/encode_shift_pooled.tsv, encode_shift_all.tsv).
# 2. Pooled designs: all 30 RBPs' inputs per cell line (cross-line) or split 15 vs 15 within a line.
# 3. Panel B: median standard error of the per-part log-share change, per design; ticks = pooled designs.
# 4. Panel C: each same-line 2-vs-2 design (RBP pairs named), sorted by window rate.
fig.savefig("supplementary/FigS3_encode_pooled.pdf"); check_figure(fig, "supplementary/FigS3_encode_pooled.pdf", final_width_in=7.0, min_pt=7); plt.close(fig)

fig, ax = plt.subplots(1, 4, figsize=(7.0, 3.6), sharey=True, gridspec_kw=dict(wspace=0.12))
for a, (col, t) in zip(ax, [("fcr_feature_decoy", "Shifted exon\nor intron"), ("fcr_window_decoy", "Shifted\nwindow"), ("fcr_expr_change", "Expression\nchange only"), ("fcr_clean_null", "Unchanged")]):
    v = D4.loc[MAIN, col] * 100
    a.barh(yy, v, color=[RES[res_of(m)] for m in MAIN], height=0.6)
    for y_, x_ in zip(yy, v): a.text(x_ + 0.3, y_, f"{x_:.1f}" if x_ >= 0.05 else "0", va="center", fontsize=7)
    a.set_title(t, fontsize=8, loc="center"); a.set_xlim(0, max(4, v.max() * 1.35))
    for s in [5.5, 3.5, 1.5]: a.axhline(s, color="#E3E3E3", lw=0.6, zorder=0)
ax[0].set_yticks(yy); ax[0].set_yticklabels([LAB[m] for m in MAIN])
fig.supxlabel("False calls among windows of each type (%, BH 0.10)", fontsize=7, y=-0.02)
for a, l in zip(ax, "ABCD"): a.text(0.0, 1.17, l, transform=a.transAxes, fontsize=9, fontweight="bold", va="bottom")
# Shows: Supplementary Figure S4: bar charts of false-call rates by decoy type at 4%/2% planted shifts. Gene-level methods call 10.0-13.8% of shifted exons/introns; window-level methods 0-0.01%.
# Changed: panel letters above two-line titles.
# Methods: supplementary/FigS4_decoy_types.pdf
# 1. Semi-synthetic PUF60 counts with 4% of features and 2% of windows given planted input-share shifts (decoys), 3 seeds.
# 2. For each decoy type, the share of those windows called at BH 0.10 (results/semisyn/semisyn_decoyrate_all_v2.tsv), mean over seeds.
# 3. Colour = input resolution.
fig.savefig("supplementary/FigS4_decoy_types.pdf"); check_figure(fig, "supplementary/FigS4_decoy_types.pdf", final_width_in=7.0, min_pt=7); plt.close(fig)

# ---- step 13 ----
fig = plt.figure(figsize=(6.1, 6.8))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.5], width_ratios=[1.3, 1], hspace=0.55, wspace=0.5)
a = fig.add_subplot(gs[0, 0])
for i, (k, lab) in enumerate(designs):
    for j, (lev, col) in enumerate([("feature", "#333333"), ("window", "white")]):
        v = po.loc[(k, lev), "gt1"] * 100
        a.barh(2 - i + (0.18 if j == 0 else -0.18), v, height=0.34, color=col, edgecolor="#333333", lw=0.8, label=["exons and introns", "windows"][j] if i == 0 else None)
        a.text(v + 0.6, 2 - i + (0.18 if j == 0 else -0.18), f"{v:.1f}", va="center", fontsize=7)
a.set_yticks([2, 1, 0]); a.set_yticklabels([d[1] for d in designs]); a.set_xlim(0, 36); a.set_xlabel("Shifted > 2-fold (%)")
a.set_title("Pooled designs"); a.legend(loc="lower right", handlelength=1); aA = a
a = fig.add_subplot(gs[0, 1])
for i, (lev, lab) in enumerate([("feature", "Exons and introns"), ("window", "Windows")]):
    for j, (dd, mkr) in enumerate([(pairs, "o"), (nulls, "^")]):
        v = dd[dd.level == lev].median_se
        a.scatter(np.full(len(v), i + (j - 0.5) * 0.35) + np.random.default_rng(j).uniform(-0.07, 0.07, len(v)), v, s=10, marker=mkr, color="#333333", alpha=0.6, lw=0, label=["K562 vs HepG2, 2-vs-2", "same line, 2-vs-2"][j] if i == 0 else None)
    for k, (kk, _) in enumerate(designs):
        a.scatter(i + 0.42, po.loc[(kk, lev), "median_se"], marker="_", s=80, color="#000000", lw=1.5, label="pooled designs" if (i == 0 and k == 0) else None)
a.set_xticks([0, 1]); a.set_xticklabels(["Exons and\nintrons", "Windows"]); a.set_xlim(-0.6, 1.7); a.set_ylim(0, 1.1)
a.set_ylabel("Median standard error (log₂)"); a.set_title("Precision")
a.legend(loc="upper center", bbox_to_anchor=(0.45, -0.3), handlelength=1, fontsize=7, ncol=1); aC = a
a = fig.add_subplot(gs[1, :])
for lev, mk_, fc in [("feature", "o", "#333333"), ("window", "s", "white")]:
    d = nulls[nulls.level == lev].set_index("name").loc[order_n]
    a.scatter(d.gt1 * 100, range(len(order_n)), marker=mk_, s=18, facecolor=fc, edgecolor="#333333", zorder=3, label=["exons and introns", "windows"][lev == "window"])
a.axvline(2, color="#6B6B6B", ls="--", lw=0.8)
a.set_yticks(range(len(order_n))); a.set_yticklabels([n.replace("null_", "").replace("_", " ") for n in order_n])
a.set_xlabel("Shifted > 2-fold (%)"); a.set_title("Same-line 2-vs-2 designs; dashed line, 2%")
a.legend(loc="lower right", handlelength=1); a.set_xlim(-0.5, 21); a.set_xticks([0, 5, 10, 15, 20]); aB = a
panel_letter(aA, "A", case="upper", dx=-0.5); panel_letter(aC, "B", case="upper", dx=-0.4); panel_letter(aB, "C", case="upper", dx=-0.5)
# Shows: Supplementary Figure S3: ENCODE inputs: pooled-design shift rates (cross-line 20.9% features, 29.7% windows; same-line 0.3-0.7%), median standard errors, and per-design same-line rates (6 of 14 above 2% of windows, maximum 19.8%).
# Changed: narrower canvas so text stays 7 pt at page width; precision legend below its panel.
# Methods: supplementary/FigS3_encode_pooled.pdf
# 1. shift-check on ENCODE size-matched input libraries (results/encode/encode_shift_pooled.tsv, encode_shift_all.tsv).
# 2. Pooled designs: all 30 RBPs' inputs per cell line (cross-line) or split 15 vs 15 within a line.
# 3. Panel B: median standard error of the per-part log-share change, per design; ticks = pooled designs.
# 4. Panel C: each same-line 2-vs-2 design (RBP pairs named), sorted by window rate.
fig.savefig("supplementary/FigS3_encode_pooled.pdf"); check_figure(fig, "supplementary/FigS3_encode_pooled.pdf", final_width_in=7.0, min_pt=7); plt.close(fig)

# ---- step 14 ----
print(ea.median_se.max(), po.median_se.max())

# ---- step 15 ----
fig = plt.figure(figsize=(6.1, 6.8))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.5], width_ratios=[1.3, 1], hspace=0.55, wspace=0.5)
a = fig.add_subplot(gs[0, 0])
for i, (k, lab) in enumerate(designs):
    for j, (lev, col) in enumerate([("feature", "#333333"), ("window", "white")]):
        v = po.loc[(k, lev), "gt1"] * 100
        a.barh(2 - i + (0.18 if j == 0 else -0.18), v, height=0.34, color=col, edgecolor="#333333", lw=0.8, label=["exons and introns", "windows"][j] if i == 0 else None)
        a.text(v + 0.6, 2 - i + (0.18 if j == 0 else -0.18), f"{v:.1f}", va="center", fontsize=7)
a.set_yticks([2, 1, 0]); a.set_yticklabels([d[1] for d in designs]); a.set_xlim(0, 36); a.set_xlabel("Shifted > 2-fold (%)")
a.set_title("Pooled designs"); a.legend(loc="lower right", handlelength=1); aA = a
a = fig.add_subplot(gs[0, 1])
for i, (lev, lab) in enumerate([("feature", "Exons and introns"), ("window", "Windows")]):
    for j, (dd, mkr) in enumerate([(pairs, "o"), (nulls, "^")]):
        v = dd[dd.level == lev].median_se
        a.scatter(np.full(len(v), i + (j - 0.5) * 0.35) + np.random.default_rng(j).uniform(-0.07, 0.07, len(v)), v, s=10, marker=mkr, color="#333333", alpha=0.6, lw=0, label=["K562 vs HepG2, 2-vs-2", "same line, 2-vs-2"][j] if i == 0 else None)
    for k, (kk, _) in enumerate(designs):
        a.scatter(i + 0.42, po.loc[(kk, lev), "median_se"], marker="_", s=80, color="#000000", lw=1.5, label="pooled designs" if (i == 0 and k == 0) else None)
a.set_xticks([0, 1]); a.set_xticklabels(["Exons and\nintrons", "Windows"]); a.set_xlim(-0.6, 1.7); a.set_ylim(0, 1.25)
a.set_ylabel("Median standard error (log₂)"); a.set_title("Precision")
a.legend(loc="upper center", bbox_to_anchor=(0.45, -0.3), handlelength=1, fontsize=7, ncol=1); aC = a
a = fig.add_subplot(gs[1, :])
for lev, mk_, fc in [("feature", "o", "#333333"), ("window", "s", "white")]:
    d = nulls[nulls.level == lev].set_index("name").loc[order_n]
    a.scatter(d.gt1 * 100, range(len(order_n)), marker=mk_, s=18, facecolor=fc, edgecolor="#333333", zorder=3, label=["exons and introns", "windows"][lev == "window"])
a.axvline(2, color="#6B6B6B", ls="--", lw=0.8)
a.set_yticks(range(len(order_n))); a.set_yticklabels([n.replace("null_", "").replace("_", " ") for n in order_n])
a.set_xlabel("Shifted > 2-fold (%)"); a.set_title("Same-line 2-vs-2 designs; dashed line, 2%")
a.legend(loc="lower right", handlelength=1); a.set_xlim(-0.5, 21); a.set_xticks([0, 5, 10, 15, 20]); aB = a
panel_letter(aA, "A", case="upper", dx=-0.5); panel_letter(aC, "B", case="upper", dx=-0.4); panel_letter(aB, "C", case="upper", dx=-0.5)
# Shows: Supplementary Figure S3: ENCODE inputs: pooled-design shift rates (cross-line 20.9% features, 29.7% windows; same-line 0.3-0.7%), median standard errors (up to 1.15), and per-design same-line rates (6 of 14 above 2% of windows, maximum 19.8%).
# Changed: precision axis extended to 1.25 so every design shows.
# Methods: supplementary/FigS3_encode_pooled.pdf
# 1. shift-check on ENCODE size-matched input libraries (results/encode/encode_shift_pooled.tsv, encode_shift_all.tsv).
# 2. Pooled designs: all 30 RBPs' inputs per cell line (cross-line) or split 15 vs 15 within a line.
# 3. Panel B: median standard error of the per-part log-share change, per design; ticks = pooled designs.
# 4. Panel C: each same-line 2-vs-2 design (RBP pairs named), sorted by window rate.
fig.savefig("supplementary/FigS3_encode_pooled.pdf"); check_figure(fig, "supplementary/FigS3_encode_pooled.pdf", final_width_in=7.0, min_pt=7); plt.close(fig)

# ---- step 16 ----
apply_figure_style(sizes=(8, 7, 7)); plt.rcParams["pdf.fonttype"] = 42
CP = pd.read_csv(R + "puf60/calls_profile.tsv", sep="\t"); CE = pd.read_csv(R + "puf60/centre_sensitivity.tsv", sep="\t")
CN = {"MCF10A_vs_MDAMB231": "MCF10A vs MDA-MB-231", "MDAMB436_vs_SUM149": "MDA-MB-436 vs SUM149"}
INP = ["window", "feature", "gene"]; COLI = {k: RES[k] for k in INP}
fig, ax = plt.subplots(2, 3, figsize=(7.0, 5.0), gridspec_kw=dict(wspace=0.55, hspace=0.75))
for r, c in enumerate(CN):
    d = CP[CP.contrast == c]; bgr = d[d.set.str.startswith("background")].iloc[0]
    a = ax[r, 0]
    for i, inp in enumerate(INP):
        g = d[(d.input == inp) & (d.set == "calls gain")].n.iloc[0]; l = d[(d.input == inp) & (d.set == "calls loss")].n.iloc[0]
        a.barh(2 - i, g, color=COLI[inp], height=0.6); a.barh(2 - i, -l, color=COLI[inp], height=0.6, alpha=0.45)
        a.text(g, 2 - i, f" {g:,}", va="center", fontsize=7); a.text(-l, 2 - i, f"{l:,} ", va="center", ha="right", fontsize=7)
    a.axvline(0, color="#333333", lw=0.8); a.set_yticks([2, 1, 0]); a.set_yticklabels([f"{x} input" for x in INP])
    lim = d[d.set != "background (5% sample)"].n.max() * 1.9; a.set_xlim(-lim, lim)
    a.set_xticks([-lim / 2, 0, lim / 2]); a.set_xticklabels([f"{lim/2/1000:.0f}k loss" if lim > 4000 else f"{lim/2:.0f} loss", "0", f"{lim/2/1000:.0f}k gain" if lim > 4000 else f"{lim/2:.0f} gain"])
    a.set_title(f"{CN[c]}: calls by direction", fontsize=8)
    a = ax[r, 1]
    for i, inp in enumerate(INP):
        for j, (s, mk_) in enumerate([("calls gain", "^"), ("calls loss", "v")]):
            v = d[(d.input == inp) & (d.set == s)].intron.iloc[0] * 100
            a.scatter(v, 2 - i + (0.15 if j == 0 else -0.15), marker=mk_, s=22, color=COLI[inp], facecolor=COLI[inp] if j == 0 else "white", linewidth=1, zorder=3)
    a.axvline(bgr.intron * 100, color="#6B6B6B", ls="--", lw=0.9)
    a.set_yticks([2, 1, 0]); a.set_yticklabels([]); a.set_xlim(0, 70); a.set_xlabel("Intronic calls (%)")
    a.set_title("Feature type", fontsize=8)
    a = ax[r, 2]
    e = CE[(CE.contrast == c) & (CE.null == "real")].set_index("input")
    for i, inp in enumerate(INP):
        vals = e.loc[inp, ["calls_reported", "calls_est_asis", "calls_est_centred", "calls_est_centred_filtered"]].values
        for k_, (v, mk_) in enumerate(zip(vals, ["o", "s", "D", "^"])):
            a.scatter(v, 2 - i + (0.27 - 0.18 * k_), marker=mk_, s=16, color=COLI[inp], zorder=3)
        a.text(1.05, 2 - i, f"shift {e.loc[inp, 'shift_m']:+.2f}", transform=a.get_yaxis_transform(), va="center", fontsize=7)
    a.set_xscale("log"); a.set_yticks([2, 1, 0]); a.set_yticklabels([]); a.set_xlabel("Calls (BH 0.05)")
    a.set_title("Normalization sensitivity", fontsize=8)
ax[0, 1].legend(handles=[Line2D([], [], marker="^", ls="", color="#4D4D4D", label="gains"), Line2D([], [], marker="v", ls="", mfc="white", mec="#4D4D4D", label="losses"),
                         Line2D([], [], ls="--", color="#6B6B6B", label="tested windows")], loc="upper right", fontsize=7, handlelength=1.2, borderaxespad=0)
fig.legend(handles=[Line2D([], [], marker=m_, ls="", color="#4D4D4D", label=l_) for m_, l_ in
                    zip(["o", "s", "D", "^"], ["as reported", "re-estimated as is", "re-centred", "re-centred, filtered"])],
           loc="lower center", ncol=4, bbox_to_anchor=(0.55, -0.04))
for a, l in zip(ax[0], "ABC"): panel_letter(a, l, case="upper", dx=-0.55 if l == "A" else -0.1)
for a, l in zip(ax[1], "DEF"): panel_letter(a, l, case="upper", dx=-0.55 if l == "D" else -0.1)
# Shows: Supplementary Figure S5: PUF60 cell-line call sets per input resolution: gains vs losses, intronic share, and call counts under re-centring. Feature/gene gains are 3.7-9.5% intronic in the first contrast; re-centring changes counts by up to 26%.
# Methods: supplementary/FigS5_puf60_calls.pdf
# 1. NB GLM at window, feature and gene input on the two PUF60 cell-line contrasts, calls at BH 0.05 (results/puf60/calls_profile.tsv).
# 2. Panel A/D: gains right, losses left (paler). B/E: share of calls in introns; dashed line = 5% sample of tested windows.
# 3. C/F: calls as reported, re-estimated without change, after re-centring the log fold-change distribution on zero, and re-centred with independent filtering (results/puf60/centre_sensitivity.tsv); "shift" = the median log2 fold change removed.
fig.savefig("supplementary/FigS5_puf60_calls.pdf"); check_figure(fig, "supplementary/FigS5_puf60_calls.pdf", final_width_in=7.0, min_pt=7); plt.close(fig)
print(CE[CE.null == "real"][["contrast", "input", "calls_reported", "calls_est_centred_filtered"]].assign(ch=lambda d: (d.calls_est_centred_filtered / d.calls_reported - 1).round(3)))

# ---- step 17 ----
from matplotlib.ticker import LogLocator, FuncFormatter
fig, ax = plt.subplots(2, 3, figsize=(7.0, 5.2), gridspec_kw=dict(wspace=0.5, hspace=0.9))
for r, c in enumerate(CN):
    d = CP[CP.contrast == c]; bgr = d[d.set.str.startswith("background")].iloc[0]
    a = ax[r, 0]
    for i, inp in enumerate(INP):
        g = d[(d.input == inp) & (d.set == "calls gain")].n.iloc[0]; l = d[(d.input == inp) & (d.set == "calls loss")].n.iloc[0]
        a.barh(2 - i, g, color=COLI[inp], height=0.6); a.barh(2 - i, -l, color=COLI[inp], height=0.6, alpha=0.45)
        a.text(g, 2 - i, f" {g:,}", va="center", fontsize=7); a.text(-l, 2 - i, f"{l:,} ", va="center", ha="right", fontsize=7)
    a.axvline(0, color="#333333", lw=0.8); a.set_yticks([2, 1, 0]); a.set_yticklabels([f"{x} input" for x in INP])
    lim = d[d.set != "background (5% sample)"].n.max() * 1.9; a.set_xlim(-lim, lim)
    a.set_xticks([-lim / 2, 0, lim / 2]); a.set_xticklabels([f"{lim/2/1000:.0f}k" if lim > 4000 else f"{lim/2:.0f}", "0", f"{lim/2/1000:.0f}k" if lim > 4000 else f"{lim/2:.0f}"])
    a.set_xlabel("← losses   calls   gains →"); a.set_title("Calls by direction", fontsize=8)
    a.text(-0.62, 1.32, CN[c], transform=a.transAxes, fontsize=8, fontweight="bold", va="bottom")
    a = ax[r, 1]
    for i, inp in enumerate(INP):
        for j, (s, mk_) in enumerate([("calls gain", "^"), ("calls loss", "v")]):
            v = d[(d.input == inp) & (d.set == s)].intron.iloc[0] * 100
            a.scatter(v, 2 - i + (0.15 if j == 0 else -0.15), marker=mk_, s=22, color=COLI[inp], facecolor=COLI[inp] if j == 0 else "white", linewidth=1, zorder=3)
    a.axvline(bgr.intron * 100, color="#6B6B6B", ls="--", lw=0.9)
    a.set_yticks([2, 1, 0]); a.set_yticklabels([]); a.set_xlim(0, 70); a.set_xlabel("Intronic calls (%)"); a.set_title("Feature type", fontsize=8)
    a = ax[r, 2]
    e = CE[(CE.contrast == c) & (CE.null == "real")].set_index("input")
    for i, inp in enumerate(INP):
        vals = e.loc[inp, ["calls_reported", "calls_est_asis", "calls_est_centred", "calls_est_centred_filtered"]].values
        for k_, (v, mk_) in enumerate(zip(vals, ["o", "s", "D", "^"])):
            a.scatter(v, 2 - i + (0.27 - 0.18 * k_), marker=mk_, s=16, color=COLI[inp], zorder=3)
        a.text(1.04, 2 - i, f"shift\n{e.loc[inp, 'shift_m']:+.2f}", transform=a.get_yaxis_transform(), va="center", fontsize=7)
    a.set_xscale("log"); a.xaxis.set_minor_formatter(NullFormatter())
    a.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v/1000:g}k" if v >= 1000 else f"{v:g}"))
    a.set_yticks([2, 1, 0]); a.set_yticklabels([]); a.set_xlabel("Calls (BH 0.05)"); a.set_title("Normalization sensitivity", fontsize=8)
fig.legend(handles=[Line2D([], [], marker="^", ls="", color="#4D4D4D", label="gains"), Line2D([], [], marker="v", ls="", mfc="white", mec="#4D4D4D", label="losses"),
                    Line2D([], [], ls="--", color="#6B6B6B", label="tested windows")]
           + [Line2D([], [], marker=m_, ls="", color="#4D4D4D", label=l_) for m_, l_ in zip(["o", "s", "D", "^"], ["as reported", "re-estimated as is", "re-centred", "re-centred, filtered"])],
           loc="lower center", ncol=4, bbox_to_anchor=(0.52, -0.08))
for a, l in zip(ax.flat, "ABCDEF"): a.text(-0.1 if l not in "AD" else -0.62, 1.05, l, transform=a.transAxes, fontsize=9, fontweight="bold", va="bottom")
# Shows: Supplementary Figure S5: PUF60 cell-line call sets per input resolution: gains vs losses, intronic share, and call counts under re-centring. Feature/gene gains are 3.7-9.5% intronic in the first contrast; re-centring with filtering lowers feature and gene calls by 20-25%.
# Changed: row headers instead of long panel titles; one legend below; plain log-axis labels.
# Methods: supplementary/FigS5_puf60_calls.pdf
# 1. NB GLM at window, feature and gene input on the two PUF60 cell-line contrasts, calls at BH 0.05 (results/puf60/calls_profile.tsv).
# 2. Panel A/D: gains right, losses left (paler). B/E: share of calls in introns; dashed line = 5% sample of tested windows.
# 3. C/F: calls as reported, re-estimated without change, after re-centring the log fold-change distribution on zero, and re-centred with independent filtering (results/puf60/centre_sensitivity.tsv); "shift" = the median log2 fold change removed.
fig.savefig("supplementary/FigS5_puf60_calls.pdf"); check_figure(fig, "supplementary/FigS5_puf60_calls.pdf", final_width_in=7.0, min_pt=7); plt.close(fig)

# ---- step 18 ----
NM = ["o", "s", "D", "P"]
fig, ax = plt.subplots(2, 3, figsize=(7.0, 5.2), gridspec_kw=dict(wspace=0.5, hspace=0.9))
for r, c in enumerate(CN):
    d = CP[CP.contrast == c]; bgr = d[d.set.str.startswith("background")].iloc[0]
    a = ax[r, 0]
    for i, inp in enumerate(INP):
        g = d[(d.input == inp) & (d.set == "calls gain")].n.iloc[0]; l = d[(d.input == inp) & (d.set == "calls loss")].n.iloc[0]
        a.barh(2 - i, g, color=COLI[inp], height=0.6); a.barh(2 - i, -l, color=COLI[inp], height=0.6, alpha=0.45)
        a.text(g, 2 - i, f" {g:,}", va="center", fontsize=7); a.text(-l, 2 - i, f"{l:,} ", va="center", ha="right", fontsize=7)
    a.axvline(0, color="#333333", lw=0.8); a.set_yticks([2, 1, 0]); a.set_yticklabels([f"{x} input" for x in INP])
    t = 20000 if r == 0 else 3000; lim = d[d.set != "background (5% sample)"].n.max() * 1.9; a.set_xlim(-lim, lim)
    a.set_xticks([-t, 0, t]); a.set_xticklabels([f"{t//1000}k", "0", f"{t//1000}k"])
    a.set_xlabel("← losses   calls   gains →"); a.set_title("Calls by direction", fontsize=8)
    a.text(-0.62, 1.32, CN[c], transform=a.transAxes, fontsize=8, fontweight="bold", va="bottom")
    a = ax[r, 1]
    for i, inp in enumerate(INP):
        for j, (s, mk_) in enumerate([("calls gain", "^"), ("calls loss", "v")]):
            v = d[(d.input == inp) & (d.set == s)].intron.iloc[0] * 100
            a.scatter(v, 2 - i + (0.15 if j == 0 else -0.15), marker=mk_, s=22, color=COLI[inp], facecolor=COLI[inp] if j == 0 else "white", linewidth=1, zorder=3)
    a.axvline(bgr.intron * 100, color="#6B6B6B", ls="--", lw=0.9)
    a.set_yticks([2, 1, 0]); a.set_yticklabels([]); a.set_xlim(0, 70); a.set_xlabel("Intronic calls (%)"); a.set_title("Feature type", fontsize=8)
    a = ax[r, 2]
    e = CE[(CE.contrast == c) & (CE.null == "real")].set_index("input")
    for i, inp in enumerate(INP):
        vals = e.loc[inp, ["calls_reported", "calls_est_asis", "calls_est_centred", "calls_est_centred_filtered"]].values
        for k_, (v, mk_) in enumerate(zip(vals, NM)):
            a.scatter(v, 2 - i + (0.27 - 0.18 * k_), marker=mk_, s=16, color=COLI[inp], zorder=3)
        a.text(1.04, 2 - i, f"shift\n{e.loc[inp, 'shift_m']:+.2f}", transform=a.get_yaxis_transform(), va="center", fontsize=7)
    a.set_xscale("log"); a.xaxis.set_minor_formatter(NullFormatter())
    tk = [500, 1000, 3000, 10000, 30000] if r == 0 else [1000, 2000, 5000]
    a.xaxis.set_major_locator(FixedLocator(tk)); a.set_xticklabels([f"{v/1000:g}k" if v >= 1000 else f"{v}" for v in tk])
    a.set_yticks([2, 1, 0]); a.set_yticklabels([]); a.set_xlabel("Calls (BH 0.05)"); a.set_title("Normalization sensitivity", fontsize=8)
fig.legend(handles=[Line2D([], [], marker="^", ls="", color="#4D4D4D", label="gains"), Line2D([], [], marker="v", ls="", mfc="white", mec="#4D4D4D", label="losses"),
                    Line2D([], [], ls="--", color="#6B6B6B", label="tested windows")]
           + [Line2D([], [], marker=m_, ls="", color="#4D4D4D", label=l_) for m_, l_ in zip(NM, ["as reported", "re-estimated as is", "re-centred", "re-centred, filtered"])],
           loc="lower center", ncol=4, bbox_to_anchor=(0.52, -0.08))
for a, l in zip(ax.flat, "ABCDEF"): a.text(-0.1 if l not in "AD" else -0.62, 1.05, l, transform=a.transAxes, fontsize=9, fontweight="bold", va="bottom")
# Shows: Supplementary Figure S5: PUF60 cell-line call sets per input resolution: gains vs losses, intronic share, and call counts under re-centring. Feature/gene gains are 3.7-9.5% intronic in the first contrast; re-centring with filtering lowers feature and gene calls by 20-25%.
# Changed: round tick values; distinct markers for the normalization variants; tick labels on panel F.
# Methods: supplementary/FigS5_puf60_calls.pdf
# 1. NB GLM at window, feature and gene input on the two PUF60 cell-line contrasts, calls at BH 0.05 (results/puf60/calls_profile.tsv).
# 2. Panel A/D: gains right, losses left (paler). B/E: share of calls in introns; dashed line = 5% sample of tested windows.
# 3. C/F: calls as reported, re-estimated without change, after re-centring the log fold-change distribution on zero, and re-centred with independent filtering (results/puf60/centre_sensitivity.tsv); "shift" = the median log2 fold change removed.
fig.savefig("supplementary/FigS5_puf60_calls.pdf"); check_figure(fig, "supplementary/FigS5_puf60_calls.pdf", final_width_in=7.0, min_pt=7); plt.close(fig)

# ---- step 19 ----
import sys
sys.path.insert(0, str(ROOT / "src"))
from clipdart.nbglm import size_factors_poscounts
c = pd.read_csv(NONO_DIR + "/counts.tsv", sep="\t")
IN = ["DMSO_IN_1", "DMSO_IN_2", "10R_IN_1", "10R_IN_2"]; IP = [x.replace("_IN_", "_IP_") for x in IN]
G = c.groupby("gene_id")[IN].sum(); gi = G.index.get_indexer(c.gene_id)
sfi = size_factors_poscounts(G.to_numpy()); sfp = size_factors_poscounts(c[IP].to_numpy(), rows=c[IP].sum(axis=1).to_numpy() > 0)
w, ip = c[IN].to_numpy(float), c[IP].to_numpy(float); rest = G.to_numpy()[gi] - w
LR = {}
for cond, cols in (("DMSO", [0, 1]), ("10R", [2, 3])):
    sel = (w[:, cols].min(1) >= 10) & (rest[:, cols].min(1) >= 10) & (ip[:, cols].min(1) >= 10)
    lr = lambda a, sf: np.log2((a[:, 0] + .5) / sf[0]) - np.log2((a[:, 1] + .5) / sf[1])
    LR[cond] = dict(win=lr(w[sel][:, cols], sfi[cols]), rest=lr(rest[sel][:, cols], sfi[cols]), ip=lr(ip[sel][:, cols], sfp[cols]))
    print(cond, sel.sum(), round(np.corrcoef(LR[cond]["win"], LR[cond]["rest"])[0, 1], 3), round(np.corrcoef(LR[cond]["ip"], LR[cond]["win"])[0, 1], 3))
PJ = json.load(open(R + "real/premise.json")); print(PJ["dispersion_trend"])

# ---- step 20 ----
apply_figure_style(sizes=(8, 7, 7)); plt.rcParams["pdf.fonttype"] = 42
fig, ax = plt.subplots(1, 5, figsize=(7.0, 2.4), gridspec_kw=dict(wspace=0.55, width_ratios=[1, 1, 1, 1, 1.15]))
pan = [("DMSO", "rest", "win", "Rest-of-gene input", "Window input"), ("10R", "rest", "win", "Rest-of-gene input", "Window input"),
       ("DMSO", "win", "ip", "Window input", "Window IP"), ("10R", "win", "ip", "Window input", "Window IP")]
for a, (cond, xk, yk, xl, yl) in zip(ax[:4], pan):
    x, y = LR[cond][xk], LR[cond][yk]
    a.scatter(x, y, s=8, color="#333333", alpha=0.6, lw=0)
    lim = max(np.abs(np.r_[x, y]).max(), 0.5) * 1.1; a.set_xlim(-lim, lim); a.set_ylim(-lim, lim)
    a.axhline(0, color="#E3E3E3", lw=0.6, zorder=0); a.axvline(0, color="#E3E3E3", lw=0.6, zorder=0)
    a.set_title(f"{cond}, r = {np.corrcoef(x, y)[0, 1]:.2f}", fontsize=8)
    a.set_xlabel(xl + "\nrep 1 − rep 2 (log₂)"); a.set_ylabel(yl + " (log₂)")
a = ax[4]; mm = [10, 30, 100, 300]
for arm, colr, mk_ in [("IP", "#000000", "o"), ("IN", "#9E9E9E", "s")]:
    a.plot(mm, [PJ["dispersion_trend"][f"mean_{m}"][arm] for m in mm], marker=mk_, ms=4, color=colr, lw=1.2, label={"IP": "IP", "IN": "input"}[arm])
a.set_xscale("log"); a.xaxis.set_major_locator(FixedLocator(mm)); a.set_xticklabels([str(m) for m in mm]); a.xaxis.set_minor_formatter(NullFormatter())
a.set_xlabel("Mean reads per window"); a.set_ylabel("Dispersion"); a.set_ylim(0, 0.55); a.set_title("Dispersion trends", fontsize=8); a.legend(loc="upper left", handlelength=1.2)
for a, l in zip(ax, "ABCDE"): panel_letter(a, l, case="upper", dx=-0.45)
# Shows: Supplementary Figure S7: NONO eCLIP scatter plots of replicate log-differences: window vs rest-of-gene input (r 0.52 DMSO, 0.20 10R) and window IP vs input (r 0.54, 0.29); IP dispersion rises 0.13 to 0.50 while input stays near 0.26.
# Methods: supplementary/FigS7_nono_lysate.pdf
# 1. NONO eCLIP chr22 counts (DMSO vs 10R, 2 IP + 2 input each) rebuilt from Flipper's shipped example with benchmark/real/prepare_nono.py.
# 2. Replicate log2 difference (rep 1 minus rep 2) after poscounts size factors, for windows with at least 10 reads in every library used (53 DMSO, 95 10R windows), as in benchmark/real/premise.py.
# 3. r = Pearson correlation. Panel E: NB dispersion of IP and input at four mean depths (results/real/premise.json).
fig.savefig("supplementary/FigS7_nono_lysate.pdf"); check_figure(fig, "supplementary/FigS7_nono_lysate.pdf", final_width_in=7.0, min_pt=7); plt.close(fig)

# ---- step 21 ----
fig, AX = plt.subplots(2, 3, figsize=(6.6, 4.6), gridspec_kw=dict(wspace=0.55, hspace=0.75))
slots = [AX[0, 0], AX[0, 1], AX[1, 0], AX[1, 1]]
for a, (cond, xk, yk, xl, yl) in zip(slots, pan):
    x, y = LR[cond][xk], LR[cond][yk]
    a.scatter(x, y, s=9, color="#333333", alpha=0.6, lw=0)
    lim = max(np.abs(np.r_[x, y]).max(), 0.5) * 1.1; a.set_xlim(-lim, lim); a.set_ylim(-lim, lim)
    a.axhline(0, color="#E3E3E3", lw=0.6, zorder=0); a.axvline(0, color="#E3E3E3", lw=0.6, zorder=0)
    a.set_title(f"{cond}: r = {np.corrcoef(x, y)[0, 1]:.2f} (n = {len(x)})", fontsize=8, loc="center")
    a.set_xlabel(xl + ", rep 1 − rep 2 (log₂)"); a.set_ylabel(yl + " (log₂)")
a = AX[0, 2]; mm = [10, 30, 100, 300]
for arm, colr, mk_ in [("IP", "#000000", "o"), ("IN", "#9E9E9E", "s")]:
    a.plot(mm, [PJ["dispersion_trend"][f"mean_{m}"][arm] for m in mm], marker=mk_, ms=4, color=colr, lw=1.2, label={"IP": "IP", "IN": "input"}[arm])
a.set_xscale("log"); a.xaxis.set_major_locator(FixedLocator(mm)); a.set_xticklabels([str(m) for m in mm]); a.xaxis.set_minor_formatter(NullFormatter())
a.set_xlabel("Mean reads per window"); a.set_ylabel("Dispersion"); a.set_ylim(0, 0.55); a.set_title("Dispersion trends", fontsize=8, loc="center"); a.legend(loc="upper left", handlelength=1.2)
AX[1, 2].axis("off")
AX[1, 2].text(0, 0.95, f"Shared variance ω² (log₂²)\nwindow vs rest-of-gene input:\n  {PJ['omega2_input_window_vs_rest']['omega2']:.3f} ± {PJ['omega2_input_window_vs_rest']['se']:.3f}\nIP vs input:\n  {PJ['omega2_IP_vs_input_window']['omega2']:.3f} ± {PJ['omega2_IP_vs_input_window']['se']:.3f}",
              transform=AX[1, 2].transAxes, va="top", fontsize=7)
for a, l in zip([AX[0, 0], AX[0, 1], AX[0, 2], AX[1, 0], AX[1, 1]], "ABCDE"):
    a.text(-0.32, 1.13, l, transform=a.transAxes, fontsize=9, fontweight="bold", va="bottom")
# Shows: Supplementary Figure S7: NONO eCLIP scatter plots of replicate log-differences: window vs rest-of-gene input (r 0.52 DMSO, 0.20 10R) and window IP vs input (r 0.54, 0.29); IP dispersion rises 0.13 to 0.50 while input stays near 0.26.
# Changed: two rows, so panel letters clear the titles; shared-variance estimates listed.
# Methods: supplementary/FigS7_nono_lysate.pdf
# 1. NONO eCLIP chr22 counts (DMSO vs 10R, 2 IP + 2 input each) rebuilt from Flipper's shipped example with benchmark/real/prepare_nono.py.
# 2. Replicate log2 difference (rep 1 minus rep 2) after poscounts size factors, for windows with at least 10 reads in every library used (53 DMSO, 95 10R windows), as in benchmark/real/premise.py.
# 3. r = Pearson correlation. Panel C: NB dispersion of IP and input at four mean depths; omega-squared from results/real/premise.json.
fig.savefig("supplementary/FigS7_nono_lysate.pdf"); check_figure(fig, "supplementary/FigS7_nono_lysate.pdf", final_width_in=7.0, min_pt=7); plt.close(fig)

# ---- step 22 ----
fig, AX = plt.subplots(2, 3, figsize=(7.3, 4.8), gridspec_kw=dict(wspace=0.55, hspace=0.85))
slots = [AX[0, 0], AX[0, 1], AX[1, 0], AX[1, 1]]
for a, (cond, xk, yk, xl, yl) in zip(slots, pan):
    x, y = LR[cond][xk], LR[cond][yk]
    a.scatter(x, y, s=9, color="#333333", alpha=0.6, lw=0)
    lim = max(np.abs(np.r_[x, y]).max(), 0.5) * 1.1; a.set_xlim(-lim, lim); a.set_ylim(-lim, lim)
    a.axhline(0, color="#E3E3E3", lw=0.6, zorder=0); a.axvline(0, color="#E3E3E3", lw=0.6, zorder=0)
    a.set_title(f"{cond}: r = {np.corrcoef(x, y)[0, 1]:.2f} (n = {len(x)})", fontsize=8, loc="center")
    a.set_xlabel(xl + "\nrep 1 − rep 2 (log₂)"); a.set_ylabel(yl + " (log₂)")
a = AX[0, 2]
for arm, colr, mk_ in [("IP", "#000000", "o"), ("IN", "#9E9E9E", "s")]:
    a.plot(mm, [PJ["dispersion_trend"][f"mean_{m}"][arm] for m in mm], marker=mk_, ms=4, color=colr, lw=1.2, label={"IP": "IP", "IN": "input"}[arm])
a.set_xscale("log"); a.xaxis.set_major_locator(FixedLocator(mm)); a.set_xticklabels([str(m) for m in mm]); a.xaxis.set_minor_formatter(NullFormatter())
a.set_xlabel("Mean reads per window"); a.set_ylabel("Dispersion"); a.set_ylim(0, 0.55); a.set_title("Dispersion trends", fontsize=8, loc="center"); a.legend(loc="upper left", handlelength=1.2)
AX[1, 2].axis("off")
AX[1, 2].text(0, 0.95, f"Shared variance ω² (log₂²)\nwindow vs rest-of-gene input:\n  {PJ['omega2_input_window_vs_rest']['omega2']:.3f} ± {PJ['omega2_input_window_vs_rest']['se']:.3f}\nIP vs input:\n  {PJ['omega2_IP_vs_input_window']['omega2']:.3f} ± {PJ['omega2_IP_vs_input_window']['se']:.3f}",
              transform=AX[1, 2].transAxes, va="top", fontsize=7)
for a, l in zip([AX[0, 0], AX[0, 1], AX[0, 2], AX[1, 0], AX[1, 1]], "ABCDE"):
    a.text(-0.32, 1.13, l, transform=a.transAxes, fontsize=9, fontweight="bold", va="bottom")
# Shows: Supplementary Figure S7: NONO eCLIP scatter plots of replicate log-differences: window vs rest-of-gene input (r 0.52 DMSO, 0.20 10R) and window IP vs input (r 0.54, 0.29); IP dispersion rises 0.13 to 0.50 while input stays near 0.26.
# Changed: axis labels on two lines so neighbours no longer collide.
# Methods: supplementary/FigS7_nono_lysate.pdf
# 1. NONO eCLIP chr22 counts (DMSO vs 10R, 2 IP + 2 input each) rebuilt from Flipper's shipped example with benchmark/real/prepare_nono.py.
# 2. Replicate log2 difference (rep 1 minus rep 2) after poscounts size factors, for windows with at least 10 reads in every library used (53 DMSO, 95 10R windows), as in benchmark/real/premise.py.
# 3. r = Pearson correlation. Panel C: NB dispersion of IP and input at four mean depths; omega-squared from results/real/premise.json.
fig.savefig("supplementary/FigS7_nono_lysate.pdf"); check_figure(fig, "supplementary/FigS7_nono_lysate.pdf", final_width_in=7.0, min_pt=7); plt.close(fig)

# ---- step 23 ----
import subprocess
p = "supplementary/supplementary_data.md"; s = open(p).read().replace("δ_w = Δlog₂ IP − Δlog₂ input", "$\\delta_w = \\Delta\\log_2 \\mathrm{IP} - \\Delta\\log_2 \\mathrm{input}$"); open(p, "w").write(s)
print(subprocess.run(["pandoc", "supplementary_data.md", "-o", "Supplementary_Data.pdf", "--pdf-engine=xelatex"], cwd="supplementary", capture_output=True, text=True).stderr[-500:])
# ---------- Supplementary Tables ----------
pj = json.load(open(R + "encode/encode_shift_pairs.json"))["results"]
libs = sorted({l for r_ in pj for l in r_["libs"]})
t1 = pd.DataFrame([dict(RBP=l.rsplit("_", 1)[0], cell_line=l.rsplit("_", 1)[1]) for l in libs])
use = {l: [r_["name"].replace("pair_", "cross-line: ").replace("null_", "same-line: ") for r_ in pj if l in r_["libs"]] for l in libs}
t1["designs"] = ["; ".join(use[l]) for l in libs]
t1["ENCODE_experiment"] = ""; t1["ENCODE_input_file"] = ""
print(len(t1), t1.RBP.nunique(), t1.cell_line.value_counts().to_dict())
J = lambda f: json.load(open(R + f))
l140 = pd.DataFrame([dict(contrast=k, **{kk: vv for kk, vv in J(f"puf60_l140p/shift_summary_{k}.json")[lv].items() if not isinstance(vv, list)}) for k in ["real", "mock"] for lv in ["feature", "window"]])
sheets = {
    "README": pd.DataFrame({"sheet": ["Table1_ENCODE_inputs", "T2_simulation", "T2_semisynthetic", "T2_PUF60_celllines", "T2_NONO", "T2_PUF60_L140P", "T2_DDX42", "T2_U2AF1_SRSF2_scores", "T2_U2AF1_SRSF2_calls", "T2_shift_PUF60", "T2_shift_ENCODE", "T2_shift_L140P", "T2_shift_DDX42", "T2_shift_U2AF1_SRSF2", "T2_runtime"],
        "contents": ["Supplementary Table 1: the 60 ENCODE size-matched input libraries (30 RBPs x K562, HepG2) and the shift-check designs each enters. Accession columns to be filled from the download manifest.",
                     "Simulation: per-setting means and SDs for every method (BH 0.05 and 0.10, AUROC, AUPRC, null p-value rates, effect-size error, runtime).",
                     "Semi-synthetic PUF60 benchmark: every method x seed x planted shift rate (0%, 1%, 4/2%, measured), including false-call rates by decoy type.",
                     "PUF60 cell-line contrasts: calls, mock calls, gain share, overlaps, 3' splice-site share, intronic share, bound share, runtime.",
                     "NONO eCLIP: tested windows, calls at BH 0.05 and 0.10, small-p fractions and runtime, real contrast and two mocks.",
                     "PUF60 wild type vs L140P: calls, AUROCs against RNA-seq and sequence truths, with bootstrap intervals.",
                     "DDX42 under SF3B1-targeting compounds: calls, near-null and mock calls, AUROCs, calls in shifted features, per contrast.",
                     "U2AF1 S34F and SRSF2 P95L: AUROC CAG-up vs UAG-down with intervals.", "U2AF1 S34F and SRSF2 P95L: calls per method, real and mock.",
                     "shift-check on PUF60 cell-line contrasts and replicate mocks.", "shift-check on ENCODE inputs: every two-versus-two and pooled design.",
                     "shift-check on PUF60 wild type vs L140P and its mock.", "shift-check on DDX42 contrasts.", "shift-check on U2AF1 and SRSF2 contrasts.",
                     "Runtime (s) and peak memory (MB) at three dataset sizes."]}),
    "Table1_ENCODE_inputs": t1,
    "T2_simulation": pd.read_csv(R + "summary/simulation_summary.tsv", sep="\t"),
    "T2_semisynthetic": pd.read_csv(R + "semisyn/semisyn_decoyrate_all_v2.tsv", sep="\t"),
    "T2_PUF60_celllines": pd.read_csv(R + "puf60/comp_summary.tsv", sep="\t"),
    "T2_NONO": pd.read_csv(R + "real/summary.tsv", sep="\t"),
    "T2_PUF60_L140P": pd.read_csv(R + "puf60_l140p/score_truth.tsv", sep="\t"),
    "T2_DDX42": pd.read_csv(R + "ddx42/ddx42_score_truth.tsv", sep="\t"),
    "T2_U2AF1_SRSF2_scores": pd.read_csv(R + "u2af1_srsf2/u2af1_score_truth.tsv", sep="\t"),
    "T2_U2AF1_SRSF2_calls": pd.read_csv(R + "u2af1_srsf2/u2s_call_counts.tsv", sep="\t"),
    "T2_shift_PUF60": pd.read_csv(R + "semisyn/shift_summary_py.tsv", sep="\t"),
    "T2_shift_ENCODE": pd.read_csv(R + "encode/encode_shift_all.tsv", sep="\t"),
    "T2_shift_L140P": l140,
    "T2_shift_DDX42": pd.read_csv(R + "ddx42/ddx42_shift_summary.tsv", sep="\t"),
    "T2_shift_U2AF1_SRSF2": pd.read_csv(R + "u2af1_srsf2/u2s_shift_summary.tsv", sep="\t"),
    "T2_runtime": pd.read_csv(R + "scaling/scaling.tsv", sep="\t"),
}
with pd.ExcelWriter("supplementary/Supplementary_Tables.xlsx", engine="openpyxl") as xw:
    for k, df in sheets.items():
        df.to_excel(xw, sheet_name=k, index=False)
        ws = xw.sheets[k]; ws.freeze_panes = "A2"
        for col in ws.columns:
            ws.column_dimensions[col[0].column_letter].width = min(60, max(10, max(len(str(c.value or "")) for c in col[:50]) + 2))
print({k: v.shape for k, v in sheets.items()})

# ---- step 24 ----
l140 = pd.DataFrame([dict(contrast=k, **{kk: vv for kk, vv in J(f"puf60_l140p/shift_summary_{k}.json")[lv].items() if not isinstance(vv, list)}) for k in ["real", "mock"] for lv in ["feature", "window"]])
sheets = {
    "README": pd.DataFrame({"sheet": ["Table1_ENCODE_inputs", "T2_simulation", "T2_semisynthetic", "T2_PUF60_celllines", "T2_NONO", "T2_PUF60_L140P", "T2_DDX42", "T2_U2AF1_SRSF2_scores", "T2_U2AF1_SRSF2_calls", "T2_shift_PUF60", "T2_shift_ENCODE", "T2_shift_L140P", "T2_shift_DDX42", "T2_shift_U2AF1_SRSF2", "T2_runtime"],
        "contents": ["Supplementary Table 1: the 60 ENCODE size-matched input libraries (30 RBPs x K562, HepG2) and the shift-check designs each enters. Accession columns to be filled from the download manifest.",
                     "Simulation: per-setting means and SDs for every method (BH 0.05 and 0.10, AUROC, AUPRC, null p-value rates, effect-size error, runtime).",
                     "Semi-synthetic PUF60 benchmark: every method x seed x planted shift rate (0%, 1%, 4/2%, measured), including false-call rates by decoy type.",
                     "PUF60 cell-line contrasts: calls, mock calls, gain share, overlaps, 3' splice-site share, intronic share, bound share, runtime.",
                     "NONO eCLIP: tested windows, calls at BH 0.05 and 0.10, small-p fractions and runtime, real contrast and two mocks.",
                     "PUF60 wild type vs L140P: calls, AUROCs against RNA-seq and sequence truths, with bootstrap intervals.",
                     "DDX42 under SF3B1-targeting compounds: calls, near-null and mock calls, AUROCs, calls in shifted features, per contrast.",
                     "U2AF1 S34F and SRSF2 P95L: AUROC CAG-up vs UAG-down with intervals.", "U2AF1 S34F and SRSF2 P95L: calls per method, real and mock.",
                     "shift-check on PUF60 cell-line contrasts and replicate mocks.", "shift-check on ENCODE inputs: every two-versus-two and pooled design.",
                     "shift-check on PUF60 wild type vs L140P and its mock.", "shift-check on DDX42 contrasts.", "shift-check on U2AF1 and SRSF2 contrasts.",
                     "Runtime (s) and peak memory (MB) at three dataset sizes."]}),
    "Table1_ENCODE_inputs": t1,
    "T2_simulation": pd.read_csv(R + "summary/simulation_summary.tsv", sep="\t"),
    "T2_semisynthetic": pd.read_csv(R + "semisyn/semisyn_decoyrate_all_v2.tsv", sep="\t"),
    "T2_PUF60_celllines": pd.read_csv(R + "puf60/comp_summary.tsv", sep="\t"),
    "T2_NONO": pd.read_csv(R + "real/summary.tsv", sep="\t"),
    "T2_PUF60_L140P": pd.read_csv(R + "puf60_l140p/score_truth.tsv", sep="\t"),
    "T2_DDX42": pd.read_csv(R + "ddx42/ddx42_score_truth.tsv", sep="\t"),
    "T2_U2AF1_SRSF2_scores": pd.read_csv(R + "u2af1_srsf2/u2af1_score_truth.tsv", sep="\t"),
    "T2_U2AF1_SRSF2_calls": pd.read_csv(R + "u2af1_srsf2/u2s_call_counts.tsv", sep="\t"),
    "T2_shift_PUF60": pd.read_csv(R + "semisyn/shift_summary_py.tsv", sep="\t"),
    "T2_shift_ENCODE": pd.read_csv(R + "encode/encode_shift_all.tsv", sep="\t"),
    "T2_shift_L140P": l140,
    "T2_shift_DDX42": pd.read_csv(R + "ddx42/ddx42_shift_summary.tsv", sep="\t"),
    "T2_shift_U2AF1_SRSF2": pd.read_csv(R + "u2af1_srsf2/u2s_shift_summary.tsv", sep="\t"),
    "T2_runtime": pd.read_csv(R + "scaling/scaling.tsv", sep="\t"),
}
with pd.ExcelWriter("supplementary/Supplementary_Tables.xlsx", engine="openpyxl") as xw:
    for k, df in sheets.items():
        df.to_excel(xw, sheet_name=k, index=False)
        ws = xw.sheets[k]; ws.freeze_panes = "A2"
        for col in ws.columns:
            ws.column_dimensions[col[0].column_letter].width = min(60, max(10, max(len(str(c.value or "")) for c in col[:50]) + 2))
print({k: v.shape for k, v in sheets.items()})
import subprocess; print(subprocess.run(["pdfinfo", "supplementary/Supplementary_Data.pdf"], capture_output=True, text=True).stdout.split("Pages:")[1].split("\n")[0])
print('done:', OUT)
