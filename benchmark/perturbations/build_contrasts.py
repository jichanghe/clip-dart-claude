"""Per-contrast method inputs (real + balanced mock) from tracks_to_windows.py output.

usage: python3 build_contrasts.py WINDOWS.tsv.gz COUNTDIR OUTDIR PROTEIN:CONTROL:CASE [PROTEIN:CONTROL:CASE ...]
  PROTEIN may be '-' when the sample sheet has one protein.
Tested windows: contrast IP sum >= 10. Pseudo-rows (window_id 'PSEUDO|<feature>', IP = 0) carry the input reads of
the rest of each feature, so feature and gene input sums equal the all-window sums (as in puf60_l140p/build_inputs.py).
Negative residuals (possible only with rounded approximate counts) are floored at zero.
Writes OUTDIR/<PROTEIN_>CASE_vs_CONTROL/{real,mock_balanced}/{counts.tsv,samples.tsv}.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

win_f, cdir, out = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
specs = [s.split(":") for s in sys.argv[4:]]
M = np.load(cdir / "counts.npy"); ss = pd.read_csv(cdir / "samplesheet.tsv", sep="\t")
col = {s: i for i, s in enumerate(ss.srr)}
ann = ["window_id", "chr", "start", "end", "strand", "gene_id", "gene_name", "feature_type_top", "feature_id"]
cat = {c: "category" for c in ["chr", "strand", "gene_id", "gene_name", "feature_type_top", "feature_id"]}
A = pd.read_csv(win_f, sep="\t", usecols=ann, dtype=cat | {"start": np.int32, "end": np.int32})
inp_all = ss.srr[ss.assay == "input"].tolist()
fcode = A.feature_id.cat.codes.values
fin = pd.DataFrame({s: np.bincount(fcode, weights=M[:, col[s]], minlength=len(A.feature_id.cat.categories))
                    for s in inp_all}, index=A.feature_id.cat.categories)
keep = M.sum(1) > 0
A = A[keep].reset_index(drop=True); M = M[keep]
for prot, ctrl, case in specs:
    for mode in ["real", "mock_balanced"]:
        s = ss[ss.condition.isin([ctrl, case]) & ((ss.protein == prot) if prot != "-" else True)].copy()
        s["lib"] = (s.condition.map({ctrl: "control", case: "case"}) + "_" + s.assay.map({"IP": "IP", "input": "IN"})
                    + "_rep" + s.replicate.astype(str))
        if mode == "mock_balanced":
            s["lib"] = [v.replace("control_", "X_").replace("case_", "control_").replace("X_", "case_")
                        if v.endswith("rep2") else v for v in s.lib]
        ip = s.srr[s.assay == "IP"].tolist(); inp = s.srr[s.assay == "input"].tolist()
        sel = M[:, [col[x] for x in ip]].sum(1) >= 10
        w = A.loc[sel, ann].copy()
        for x in ip + inp:
            w[x] = M[sel, col[x]]
        for c in cat:
            w[c] = w[c].astype(str)
        feats = w.feature_id.unique()
        resid = np.clip(fin.loc[feats, inp].values - w.groupby("feature_id")[inp].sum().loc[feats].values, 0, None)
        fg = w.drop_duplicates("feature_id").set_index("feature_id")
        pr = pd.DataFrame({"window_id": ["PSEUDO|" + f for f in feats], "chr": "chrPseudo", "start": 0, "end": 100,
                           "strand": "+", "gene_id": fg.loc[feats, "gene_id"].values,
                           "gene_name": fg.loc[feats, "gene_name"].values, "feature_type_top": "NA", "feature_id": feats})
        for x in ip:
            pr[x] = 0
        for j, x in enumerate(inp):
            pr[x] = np.rint(resid[:, j]).astype(int)
        lib = dict(zip(s.srr, s.lib))
        name = (f"{prot}_" if prot != "-" else "") + f"{case}_vs_{ctrl}"
        d = out / name / mode; (d / "out").mkdir(parents=True, exist_ok=True)
        pd.concat([w[ann + ip + inp], pr[ann + ip + inp]], ignore_index=True).rename(columns=lib).to_csv(
            d / "counts.tsv", sep="\t", index=False)
        smp = pd.DataFrame({"sample": sorted(lib.values())})
        smp["condition"] = smp["sample"].str.split("_").str[0].map({"control": "ctrl", "case": "trt"})
        smp["assay"] = smp["sample"].str.split("_").str[1]
        smp["replicate"] = smp["sample"].str[-1].astype(int)
        smp.to_csv(d / "samples.tsv", sep="\t", index=False)
        print(name, mode, "tested windows", int(sel.sum()), flush=True)
