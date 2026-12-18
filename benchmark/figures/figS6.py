#!/usr/bin/env python3
"""Supplementary Figure S6: evidence for the GSE280898 sample-label correction.

usage: python3 figS6.py COUNTS SAMPLESHEET WINDOWS SS3 SKIPPER_DIR OUT.pdf
  COUNTS       puf60_window_counts_min20.tsv.gz: window counts of the 26 GSE280899/GSE280898 libraries, windows with
               >= 20 reads summed over libraries (made from the per-library counts by s6_matrix.py; Zenodo data deposit)
  SAMPLESHEET  samplesheet.tsv (deposited GEO titles)
  WINDOWS      windows.tsv.gz (GENCODE v49 window annotation)
  SS3          ss3_context.tsv.gz (3' splice sites: chr, strand, ss3)
  SKIPPER_DIR  folder holding GEO GSE280898's *.reproducible_enriched_windows.tsv.gz (V5, WT-PUF60, L140P-PUF60)
Prints every value shown and draws a three-panel PDF."""
import sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

COUNTS, SHEET, WIN, SS3F, SKD, OUT = sys.argv[1:7]
C = pd.read_csv(COUNTS, sep="\t", index_col=0)
keep = set(C.index)
A = pd.concat(ch[ch.window_id.isin(keep)] for ch in pd.read_csv(WIN, sep="\t", chunksize=2_000_000,
              usecols=["window_id", "chr", "start", "end", "strand", "feature_type_top"])).set_index("window_id").reindex(C.index)
s3 = pd.read_csv(SS3F, sep="\t", usecols=["chr", "strand", "ss3"])
S3 = {k: np.sort(g.ss3.values) for k, g in s3.groupby(["chr", "strand"])}

def d_ss3(chr_, start, end, strand):
    d = np.full(len(chr_), np.inf)
    df = pd.DataFrame({"c": chr_, "s": start, "e": end, "st": strand}).reset_index(drop=True)
    for (c, st), g in df.groupby(["c", "st"]):
        p = S3.get((c, st))
        if p is None: continue
        if st == "+":
            e = g.e.values - 1; i = np.searchsorted(p, e, side="left"); ok = i < len(p)
            dd = np.full(len(g), np.inf); dd[ok] = p[i[ok]] - e[ok]
        else:
            e = g.s.values; i = np.searchsorted(p, e, side="right") - 1; ok = i >= 0
            dd = np.full(len(g), np.inf); dd[ok] = e[ok] - p[i[ok]]
        d[g.index.values] = dd
    return d

A["d"] = d_ss3(A.chr.values, A.start.values, A.end.values, A.strand.values)
A["ss3_up"] = (A.d >= 0) & (A.d <= 50)
intr = (A.feature_type_top == "INTRON").values
cpm = C / C.sum() * 1e6
G = {"Endogenous PUF60 IP (MDA-MB-231)": (["SRR31195406", "SRR31195404"], ["SRR31195378", "SRR31195376"]),
     '"V5 IP" (SRR...386, 384)': (["SRR31195386", "SRR31195384"], ["SRR31195362", "SRR31195360"]),
     '"WT-PUF60-V5 IP" (SRR...394, 392)': (["SRR31195394", "SRR31195392"], ["SRR31195362", "SRR31195360"]),
     "L140P-PUF60-V5 IP": (["SRR31195390", "SRR31195388"], ["SRR31195366", "SRR31195364"])}
ENR = {k: np.log2((cpm[a].mean(axis=1) + 0.05) / (cpm[b].mean(axis=1) + 0.05)) for k, (a, b) in G.items()}
dec, top5k = {}, {}
for k, e in ENR.items():
    ei = e[intr]; s = A.ss3_up[intr]
    q = pd.qcut(ei.rank(method="first"), 10, labels=False) + 1
    dec[k] = s.groupby(q.values).mean().values * 100
    top5k[k] = s.loc[ei.sort_values(ascending=False).index[:5000]].mean() * 100
libs = ["SRR31195406", "SRR31195404", "SRR31195386", "SRR31195384", "SRR31195394", "SRR31195392", "SRR31195390", "SRR31195388",
        "SRR31195362", "SRR31195360", "SRR31195366", "SRR31195364", "SRR31195378", "SRR31195376"]
R = np.corrcoef(np.log2(cpm[libs] + 1).values.T)

idx = {}
Ar = A.reset_index()
for (c, st), g in Ar.groupby(["chr", "strand"]):
    g = g.sort_values("start"); idx[(c, st)] = (g.start.values, g.end.values, g.index.values)
def map_mid(t):
    mid = ((t.start + t.end) // 2).values; out = np.full(len(t), -1)
    for (c, st), g in t.reset_index(drop=True).groupby(["chr", "strand"]):
        if (c, st) not in idx: continue
        s, e, ii = idx[(c, st)]; m = mid[g.index.values]
        j = np.searchsorted(s, m, side="right") - 1; ok = j >= 0
        ok[ok] &= e[j[ok]] > m[ok]
        out[g.index.values[ok]] = ii[j[ok]]
    return out
TAB = {"V5": "GSE280898_V5-26-02-2024-18-43-43", "WT-PUF60": "GSE280898_WT-PUF60-26-02-2024-18-43-43",
       "L140P-PUF60": "GSE280898_L140P-PUF60-26-02-2024-18-43-43"}
ENRa = {k: v.values for k, v in ENR.items()}
match, tab_ss3 = {}, {}
for tn, f in TAB.items():
    t = pd.read_csv(os.path.join(SKD, f + ".reproducible_enriched_windows.tsv.gz"), sep="\t",
                    usecols=["chr", "start", "end", "strand", "enrichment_l2or_mean"])
    j = map_mid(t); ok = j >= 0
    match[tn] = {k: spearmanr(t.enrichment_l2or_mean.values[ok], ENRa[k][j[ok]]).statistic for k in ENR}
    t["d"] = d_ss3(t.chr.values, t.start.values, t.end.values, t.strand.values)
    tt = t.sort_values("enrichment_l2or_mean", ascending=False).head(5000)
    tab_ss3[tn] = ((tt.d >= 0) & (tt.d <= 100)).mean() * 100
print("correlations\n", pd.DataFrame(R, index=libs, columns=libs).round(2))
print("3'SS share by decile\n", pd.DataFrame(dec, index=range(1, 11)).round(2).T)
print("top 5,000 intronic:", {k: round(v, 2) for k, v in top5k.items()})
print("Spearman vs deposited tables\n", pd.DataFrame(match).round(3)); print("tables, top 5,000 within 0-100 nt:", tab_ss3)

LAB = {"SRR31195406": "Endogenous IP 1", "SRR31195404": "Endogenous IP 2", "SRR31195386": '"V5 IP" 1', "SRR31195384": '"V5 IP" 2',
       "SRR31195394": '"WT-PUF60-V5 IP" 1', "SRR31195392": '"WT-PUF60-V5 IP" 2', "SRR31195390": "L140P IP 1", "SRR31195388": "L140P IP 2",
       "SRR31195362": '"V5 IN" 1', "SRR31195360": '"V5 IN" 2', "SRR31195366": "L140P IN 1", "SRR31195364": "L140P IN 2",
       "SRR31195378": "Endogenous IN 1", "SRR31195376": "Endogenous IN 2"}
GC = dict(zip(G, [("#000000", "o", "-"), ("#0072B2", "s", "-"), ("#D55E00", "^", "--"), ("#999999", "D", ":")]))
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 7, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "pdf.fonttype": 42, "savefig.bbox": "tight"})
fig = plt.figure(figsize=(7.0, 7.6))
gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], hspace=0.55, wspace=0.55)
a = fig.add_subplot(gs[0, :]); im = a.imshow(R, cmap="Greys", vmin=0, vmax=1, aspect="auto")
for i in range(len(libs)):
    for j in range(len(libs)):
        a.text(j, i, f"{R[i, j]:.2f}", ha="center", va="center", fontsize=7, color="white" if R[i, j] > 0.6 else "black")
a.set_xticks(range(len(libs))); a.set_xticklabels([LAB[l] for l in libs], rotation=45, ha="right", rotation_mode="anchor")
a.set_yticks(range(len(libs))); a.set_yticklabels([f"{LAB[l]} ({l[-3:]})" for l in libs]); a.tick_params(length=0)
for sp in a.spines.values(): sp.set_visible(False)
for bb in [1.5, 3.5, 5.5, 7.5, 11.5]: a.axhline(bb, color="white", lw=2); a.axvline(bb, color="white", lw=2)
a.set_title(f"Pearson r of log2(CPM + 1) across {len(C):,} windows", loc="left")
cb = fig.colorbar(im, ax=a, fraction=0.025, pad=0.01); cb.set_label("r"); cb.set_ticks([0, 0.5, 1])
b = fig.add_subplot(gs[1, 0])
for k, v in dec.items():
    c, m, ls = GC[k]; b.plot(range(1, 11), v, color=c, marker=m, ms=4, ls=ls, lw=1.2, label=f"{k}: top 5,000 {top5k[k]:.1f}%")
b.set_xticks(range(1, 11)); b.set_xlabel("Enrichment decile over input (intronic windows)")
b.set_ylabel("Ending 0-50 nt upstream of a 3'SS (%)"); b.set_title("3' splice-site signature", loc="left")
b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.25), handlelength=2.2)
c_ = fig.add_subplot(gs[1, 1]); M = pd.DataFrame(match)[list(TAB)].reindex(list(ENR)).values
im2 = c_.imshow(M, cmap="RdBu_r", vmin=-0.7, vmax=0.7, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        c_.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=7, color="white" if abs(M[i, j]) > 0.45 else "black")
c_.set_xticks(range(3)); c_.set_xticklabels([f'"{t.replace("-PUF60", "")}"\n{tab_ss3[t]:.0f}%' for t in TAB])
c_.set_xlabel("Deposited table (share of top 5,000\nwindows ending 0-100 nt before a 3'SS)")
c_.set_yticks(range(4)); c_.set_yticklabels(["Endogenous IP", '"V5 IP"', '"WT-PUF60-V5 IP"', "L140P IP"]); c_.tick_params(length=0)
for sp in c_.spines.values(): sp.set_visible(False)
c_.set_title("Match to the authors' tables (rho)", loc="left")
cb2 = fig.colorbar(im2, ax=c_, fraction=0.05, pad=0.02); cb2.set_ticks([-0.5, 0, 0.5])
for ax_, l, dx in [(a, "A", -0.17), (b, "B", -0.25), (c_, "C", -0.65)]:
    ax_.text(dx, 1.04, l, transform=ax_.transAxes, fontsize=9, fontweight="bold", va="bottom")
fig.savefig(OUT); print("wrote", OUT)
