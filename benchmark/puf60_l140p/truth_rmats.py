"""Functional truth for PUF60 WT vs L140P from the authors' rMATS skipped-exon table (L140P = sample 1, WT = sample 2).

usage: python3 -I truth_rmats.py <rmats SE.MATS.JC.txt.gz> <comp real counts.tsv> <features_v5.pkl> <out.tsv>

Exons (chr, strand, start, end) are labelled
  skipped   : any event with FDR < 0.01 and IncLevelDifference <= -0.10 (less inclusion in L140P)
  unchanged : all events with FDR > 0.5 and |IncLevelDifference| < 0.02 and mean junction reads >= 10 per replicate in both arms
Exons matching neither (or both) are dropped. Each labelled exon is mapped to the tested windows whose 3' end lies 0-50 nt upstream
of its 3' splice site (the polypyrimidine-tract region PUF60 binds). A window linked to exons of both labels is dropped.
"""
import sys

import numpy as np
import pandas as pd

rm, counts, feats, out = sys.argv[1:5]
r = pd.read_csv(rm, sep="\t")
r = r.loc[:, ~r.columns.duplicated()]


def mean_reads(col):
    return r[col].astype(str).str.split(",").map(lambda v: np.mean([float(x) for x in v if x not in ("", "NA")] or [0]))


r["reads1"] = mean_reads("IJC_SAMPLE_1") + mean_reads("SJC_SAMPLE_1")
r["reads2"] = mean_reads("IJC_SAMPLE_2") + mean_reads("SJC_SAMPLE_2")
pos = (r.FDR < 0.01) & (r.IncLevelDifference <= -0.10)
neg = (r.FDR > 0.5) & (r.IncLevelDifference.abs() < 0.02) & (r.reads1 >= 10) & (r.reads2 >= 10)
r["key"] = r.chr + ":" + r.strand + ":" + r.exonStart_0base.astype(str) + "-" + r.exonEnd.astype(str)
g = r.assign(pos=pos, neg=neg, any=True).groupby("key").agg(pos=("pos", "any"), neg=("neg", "all"), chr=("chr", "first"),
                                                          strand=("strand", "first"), s=("exonStart_0base", "first"),
                                                          e=("exonEnd", "first"), dpsi=("IncLevelDifference", "min"))
g["label"] = np.where(g.pos & ~g.neg, "skipped", np.where(g.neg & ~g.pos, "unchanged", ""))
g = g[g.label != ""]
g["ss3"] = np.where(g.strand == "+", g.s, g.e - 1)   # 0-based first transcribed base of the exon

c = pd.read_csv(counts, sep="\t", usecols=["window_id", "chr", "start", "end", "strand"], dtype={"window_id": str})
c = c[~c.window_id.str.startswith("PSEUDO|")].reset_index(drop=True)
rows = []
for (ch, st), w in c.groupby(["chr", "strand"]):
    ex = g[(g.chr == ch) & (g.strand == st)]
    if ex.empty:
        continue
    tip = (w.end.values - 1) if st == "+" else w.start.values          # window 3' end in transcript orientation
    o = np.argsort(tip); tip_s = tip[o]
    for k, x in ex.iterrows():
        lo, hi = (x.ss3 - 50, x.ss3) if st == "+" else (x.ss3, x.ss3 + 50)
        i0, i1 = np.searchsorted(tip_s, lo, "left"), np.searchsorted(tip_s, hi, "right")
        for j in o[i0:i1]:
            rows.append((w.window_id.values[j], k, x.label, x.dpsi))
t = pd.DataFrame(rows, columns=["window_id", "exon", "label", "dpsi"])
lab = t.groupby("window_id").label.agg(lambda v: v.iloc[0] if v.nunique() == 1 else "")
t = t[t.window_id.map(lab) != ""].drop_duplicates("window_id")
f = pd.read_pickle(feats).set_index("window_id")
t = t.join(f[["enr_wt", "enr_l140p", "ipcpm_wt", "Y_run", "U"]], on="window_id")
t.to_csv(out, sep="\t", index=False)
print("exons:", g.label.value_counts().to_dict())
print("windows:", t.label.value_counts().to_dict())
print("WT-bound (enr_wt >= 1) windows:", t[t.enr_wt >= 1].label.value_counts().to_dict())
print(t.groupby("label")[["enr_wt", "enr_l140p", "Y_run"]].median().round(2))
