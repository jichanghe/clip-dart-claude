"""U2AF1 S34F vs wild type (GSE164666): sequence truth at 3' splice sites and scores for every method.

usage: python3 score_u2af1.py ROOT SS3_CONTEXT.tsv.gz OUT_PREFIX
ROOT holds U2AF1_S34F_vs_WT/{real,mock_balanced} (build_contrasts.py; methods run).
SS3_CONTEXT from splice_site_context.py: chr, strand, ss3 (0-based first exon base), intron_end20, exon_start3.
Truth: tested windows whose 3' end lies 0-50 nt upstream of an AG 3' splice site with C (CAG) or T (UAG) at -3, bound by
wild-type U2AF1 (IP/input CPM enrichment >= 1 log2); a window near both kinds is dropped. Expectation: binding rises at
CAG relative to UAG sites in S34F. Score: AUROC of sign(log2FC) x -log10 p (untested 0), 1,000 stratified bootstrap
resamples (seed 0). Writes OUT_PREFIX_truth_ss3.tsv and OUT_PREFIX_score_truth.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

root, ssf, pre = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
name = "U2AF1_S34F_vs_WT"
MN = {"nbglm_window": "NB GLM (window)", "nbglm_feature": "NB GLM (feature)", "nbglm_gene": "NB GLM (gene)",
      "edger_int": "edgeR (window)", "deseq2_int_paired": "DESeq2 (window)", "dewseq": "DEWSeq (window)",
      "flipper_INf": "Flipper INf (feature)", "flipper_INg": "Flipper INg (gene)", "dart": "CLIP-DART v0.1",
      "dart_robust_t_indep": "CLIP-DART v0.2"}
RES = {"nbglm_window": "window", "nbglm_feature": "feature", "nbglm_gene": "gene", "edger_int": "window",
       "deseq2_int_paired": "window", "dewseq": "window", "flipper_INf": "feature", "flipper_INg": "gene",
       "dart": "adaptive", "dart_robust_t_indep": "adaptive"}
s3 = pd.read_csv(ssf, sep="\t", dtype={"chr": str}); s3 = s3[s3.intron_end20.str.len() == 20]
s3["ag"] = s3.intron_end20.str[-2:]; s3["m3"] = s3.intron_end20.str[-3]
print("3'SS", len(s3), "AG share", round((s3.ag == "AG").mean(), 4),
      "-3 base among AG", s3[s3.ag == "AG"].m3.value_counts(normalize=True).round(3).to_dict())
s3 = s3[(s3.ag == "AG") & s3.m3.isin(["C", "T"])]
smp = pd.read_csv(root / name / "real" / "samples.tsv", sep="\t")
cc = pd.read_csv(root / name / "real" / "counts.tsv", sep="\t", dtype={"window_id": str, "chr": str},
                 usecols=["window_id", "chr", "start", "end", "strand"] + smp["sample"].tolist())
tot = cc[smp["sample"]].sum(); c = cc[~cc.window_id.str.startswith("PSEUDO|")].reset_index(drop=True)
rows = []
for (ch, st), w in c.groupby(["chr", "strand"]):
    ex = s3[(s3.chr == ch) & (s3.strand == st)]
    if ex.empty:
        continue
    tip = (w.end.values - 1) if st == "+" else w.start.values
    o = np.argsort(tip); ts = tip[o]
    for x in ex.itertuples():
        lo, hi = (x.ss3 - 50, x.ss3) if st == "+" else (x.ss3, x.ss3 + 50)
        for j in o[np.searchsorted(ts, lo, "left"):np.searchsorted(ts, hi, "right")]:
            rows.append((w.window_id.values[j], x.m3))
t = pd.DataFrame(rows, columns=["window_id", "m3"])
lab = t.groupby("window_id").m3.agg(lambda v: v.iloc[0] if v.nunique() == 1 else "")
t = t[t.window_id.map(lab) != ""].drop_duplicates("window_id")
ci = c.set_index("window_id")
cpm = lambda cols: (ci.loc[t.window_id, cols] / tot[cols] * 1e6).mean(axis=1).values
pick = lambda p: [x for x in smp["sample"] if x.startswith(p)]
t["enr_wt"] = np.log2((cpm(pick("control_IP")) + 0.05) / (cpm(pick("control_IN")) + 0.05))
t["enr_s34f"] = np.log2((cpm(pick("case_IP")) + 0.05) / (cpm(pick("case_IN")) + 0.05))
t.to_csv(f"{pre}_truth_ss3.tsv", sep="\t", index=False)
tr = t[t.enr_wt >= 1].set_index("window_id"); y = (tr.m3 == "C").astype(int).values
print("WT-bound truth windows: CAG", int(y.sum()), "UAG", int((1 - y).sum()))
rng = np.random.default_rng(0); ip, ineg = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
boots = [np.r_[rng.choice(ip, ip.size), rng.choice(ineg, ineg.size)] for _ in range(1000)]
f = pd.read_csv(root / name / "real" / "shift_feature.tsv.gz", sep="\t"); sf = set(f.id[f.padj < 0.10])
cf = pd.read_csv(root / name / "real" / "counts.tsv", sep="\t", usecols=["window_id", "feature_id"], dtype=str)
sfw = cf[~cf.window_id.str.startswith("PSEUDO|")].set_index("window_id").feature_id.isin(sf)


def load(mode, k):
    p = root / name / mode / "out" / f"{k}.tsv"
    if not p.exists():
        return None
    r = pd.read_csv(p, sep="\t", dtype={"window_id": str}).drop_duplicates("window_id")
    return r[~r.window_id.str.startswith("PSEUDO|")].set_index("window_id")


out = []
for k, n in MN.items():
    r = load("real", k)
    pv = r.pvalue.clip(lower=1e-300); sc = (np.sign(r.log2FC) * -np.log10(pv)).reindex(tr.index).fillna(0).values
    cal = r.padj < 0.05; dec = cal & (r.log2FC < 0); m = load("mock_balanced", k)
    a = [roc_auc_score(y[bb], sc[bb]) for bb in boots]
    out.append(dict(method=n, input=RES[k], calls=int(cal.sum()), mock_calls=int((m.padj < 0.05).sum()) if m is not None else np.nan,
                    auroc_CAG_up=roc_auc_score(y, sc), lo95=np.percentile(a, 2.5), hi95=np.percentile(a, 97.5),
                    dec_rate_TAG=float(dec.reindex(tr.index[y == 0]).fillna(False).mean()),
                    dec_rate_CAG=float(dec.reindex(tr.index[y == 1]).fillna(False).mean()),
                    calls_in_shifted=float(sfw.reindex(cal[cal].index).fillna(False).mean()) if cal.any() else np.nan))
raw = (tr.enr_s34f - tr.enr_wt).values; a = [roc_auc_score(y[bb], raw[bb]) for bb in boots]
out.append(dict(method="raw enrichment change (no test)", auroc_CAG_up=roc_auc_score(y, raw),
                lo95=np.percentile(a, 2.5), hi95=np.percentile(a, 97.5)))
U = pd.DataFrame(out); U.to_csv(f"{pre}_score_truth.tsv", sep="\t", index=False, float_format="%.4g")
print(U[["method", "calls", "mock_calls", "auroc_CAG_up", "lo95", "hi95"]].round(3).to_string(index=False))
