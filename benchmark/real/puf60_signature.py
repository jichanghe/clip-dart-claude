"""PUF60 binding signature by enrichment decile (GSE280899).

usage: python3 -I puf60_signature.py <features.pkl> <out.tsv>

features.pkl comes from features.py: one row per tested window (union over both contrasts, 904,788 windows)
with pooled IP/input log2 enrichment over all 16 libraries, exon flag, ss3_up (window 3' end within 50 nt
upstream of an annotated 3' splice site), longest pyrimidine run and U content. No depth filter is applied.
"""
import sys

import pandas as pd

f = pd.read_pickle(sys.argv[1])
rows = []
for name, sub in (("intronic", f[f.exon == 0]), ("exonic", f[f.exon == 1])):
    dec = pd.qcut(sub.enr.rank(method="first"), 10, labels=False) + 1
    g = sub.groupby(dec).agg(n=("U", "size"), ss3_up=("ss3_up", "mean"), longest_Y_run=("Y_run", "mean"),
                             U=("U", "mean"), median_enr=("enr", "median"))
    g.insert(0, "windows", name)
    rows.append(g.reset_index(names="decile"))
out = pd.concat(rows)
out.to_csv(sys.argv[2], sep="\t", index=False, float_format="%.4f")
print(out.to_string(index=False))
