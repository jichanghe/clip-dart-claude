"""shift-check on every contrast directory built by build_contrasts.py.
usage: python3 shift_contrasts.py OUTDIR SUMMARY.tsv   (writes shift_{feature,window}.tsv.gz in each real/mock dir)"""
import sys
from pathlib import Path

import pandas as pd

from clipdart.shiftcheck import parts_from_windows, share_shift

root, summ = Path(sys.argv[1]), sys.argv[2]
rows = []
for d in sorted(p.parent for p in root.glob("*/*/samples.tsv")):
    c = pd.read_csv(d / "counts.tsv", sep="\t", dtype={"window_id": str, "gene_id": str, "feature_id": str}, low_memory=False)
    smp = pd.read_csv(d / "samples.tsv", sep="\t"); libs = smp["sample"][smp.assay == "IN"].tolist()
    trt = (smp.set_index("sample").loc[libs, "condition"] == "trt").astype(int).values
    feat, win = parts_from_windows(c, libs, "window_id", "feature_id", "gene_id")
    for lv, (ids, a, b) in [("feature", feat), ("window", win)]:
        r = share_shift(a, b, trt, ids=ids, level=lv)
        r.table.to_csv(d / f"shift_{lv}.tsv.gz", sep="\t", index=False)
        sm = r.summary()
        rows.append(dict(dataset=d.parent.name, mode=d.name, **{k: sm[k] for k in
                    ["level", "n", "frac_abs_gt_0.5", "frac_abs_gt_1", "frac_abs_gt_2", "median_se"]}))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(summ, sep="\t", index=False, float_format="%.5g")
