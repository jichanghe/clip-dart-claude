"""DDX42 (GSE220185 eCLIP, GSE220845 rMATS): splicing truth and scores for every method.

usage: python3 score_ddx42.py ROOT RMATS_DIR OUT_PREFIX
ROOT holds WX-2-43_vs_DMSO, WX-2-23_vs_WX-2-43 and PladB_vs_DMSO (build_contrasts.py; methods run).
Truth: rMATS SE exons skipped under the drug (FDR < 0.01, dPSI <= -0.10, drug minus control) or unchanged
(FDR > 0.5, |dPSI| < 0.02, >= 10 mean junction reads in both arms), mapped to tested windows whose 3' end lies
0-100 nt upstream of the 3' splice site, kept if bound in the control arm (IP/input CPM enrichment >= 1 log2).
Score: AUROC of -log10 p (direction-free; untested windows score 0), 1,000 stratified bootstrap resamples (seed 0).
Shifted features: shift-check FDR < 0.10 (as for PUF60).
Writes OUT_PREFIX_truth_summary.tsv, OUT_PREFIX_score_truth.tsv, OUT_PREFIX_shifted_feature_baseline.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

root, rmd, pre = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
RM = {"WX-2-43_vs_DMSO": "GSE220845_DMSO-DMSO_DMSO-WX-2-43_SE.MATS.JC.txt.gz",
      "WX-2-23_vs_WX-2-43": "GSE220845_DMSO-WX-2-43_DMSO-WX-2-23_SE.MATS.JC.txt.gz",
      "PladB_vs_DMSO": "GSE220845_DMSO-DMSO_DMSO-PladB_SE.MATS.JC.txt.gz"}
MN = {"nbglm_window": "NB GLM (window)", "nbglm_feature": "NB GLM (feature)", "nbglm_gene": "NB GLM (gene)",
      "edger_int": "edgeR interaction (window)", "deseq2_int_paired": "DESeq2 paired (window)",
      "dewseq": "DEWSeq (window, one-sided)", "flipper_INf": "Flipper INf (feature)", "flipper_INg": "Flipper INg (gene)",
      "dart": "CLIP-DART v0.1", "dart_robust_t_indep": "CLIP-DART v0.2"}
RES = {"nbglm_window": "window", "nbglm_feature": "feature", "nbglm_gene": "gene", "edger_int": "window",
       "deseq2_int_paired": "window", "dewseq": "window", "flipper_INf": "feature", "flipper_INg": "gene",
       "dart": "adaptive", "dart_robust_t_indep": "adaptive"}


def mean_reads(s):
    return s.astype(str).str.split(",").map(lambda v: np.mean([float(x) for x in v if x not in ("", "NA")] or [0]))


def load(name, mode, k):
    p = root / name / mode / "out" / f"{k}.tsv"
    if not p.exists():
        return None
    r = pd.read_csv(p, sep="\t", dtype={"window_id": str}).drop_duplicates("window_id")
    return r[~r.window_id.str.startswith("PSEUDO|")].set_index("window_id")


def shifted(name):
    f = pd.read_csv(root / name / "real" / "shift_feature.tsv.gz", sep="\t"); sf = set(f.id[f.padj < 0.10])
    c = pd.read_csv(root / name / "real" / "counts.tsv", sep="\t", usecols=["window_id", "feature_id"], dtype=str)
    return c[~c.window_id.str.startswith("PSEUDO|")].set_index("window_id").feature_id.isin(sf)


def truth(name):
    r = pd.read_csv(rmd / RM[name], sep="\t"); r = r.loc[:, ~r.columns.duplicated()]
    r["reads1"] = mean_reads(r.IJC_SAMPLE_1) + mean_reads(r.SJC_SAMPLE_1)
    r["reads2"] = mean_reads(r.IJC_SAMPLE_2) + mean_reads(r.SJC_SAMPLE_2)
    d = -r.IncLevelDifference
    pos = (r.FDR < 0.01) & (d <= -0.10)
    neg = (r.FDR > 0.5) & (d.abs() < 0.02) & (r.reads1 >= 10) & (r.reads2 >= 10)
    r["key"] = r.chr + ":" + r.strand + ":" + r.exonStart_0base.astype(str) + "-" + r.exonEnd.astype(str)
    g = r.assign(pos=pos, neg=neg, dc=d).groupby("key").agg(pos=("pos", "any"), neg=("neg", "all"), chr=("chr", "first"),
        strand=("strand", "first"), s=("exonStart_0base", "first"), e=("exonEnd", "first"), dpsi=("dc", "min"))
    g["label"] = np.where(g.pos & ~g.neg, "skipped", np.where(g.neg & ~g.pos, "unchanged", "")); g = g[g.label != ""]
    g["ss3"] = np.where(g.strand == "+", g.s, g.e - 1)
    smp = pd.read_csv(root / name / "real" / "samples.tsv", sep="\t")
    cc = pd.read_csv(root / name / "real" / "counts.tsv", sep="\t", dtype={"window_id": str, "chr": str},
                     usecols=["window_id", "chr", "start", "end", "strand"] + smp["sample"].tolist())
    tot = cc[smp["sample"]].sum(); c = cc[~cc.window_id.str.startswith("PSEUDO|")].reset_index(drop=True)
    rows = []
    for (ch, st), w in c.groupby(["chr", "strand"]):
        ex = g[(g.chr == ch) & (g.strand == st)]
        if ex.empty:
            continue
        tip = (w.end.values - 1) if st == "+" else w.start.values
        o = np.argsort(tip); ts = tip[o]
        for k, x in zip(ex.index, ex.itertuples()):
            lo, hi = (x.ss3 - 100, x.ss3) if st == "+" else (x.ss3, x.ss3 + 100)
            for j in o[np.searchsorted(ts, lo, "left"):np.searchsorted(ts, hi, "right")]:
                rows.append((w.window_id.values[j], k, x.label, x.dpsi))
    t = pd.DataFrame(rows, columns=["window_id", "exon", "label", "dpsi"])
    lab = t.groupby("window_id").label.agg(lambda v: v.iloc[0] if v.nunique() == 1 else "")
    t = t[t.window_id.map(lab) != ""].drop_duplicates("window_id")
    ci = c.set_index("window_id")
    cpm = lambda cols: (ci.loc[t.window_id, cols] / tot[cols] * 1e6).mean(axis=1).values
    ipc = [x for x in smp["sample"] if x.startswith("control_IP")]; inc = [x for x in smp["sample"] if x.startswith("control_IN")]
    t["enr_ctrl"] = np.log2((cpm(ipc) + 0.05) / (cpm(inc) + 0.05))
    b = t[t.enr_ctrl >= 1]
    summ = dict(contrast=name, exons_skipped=int((g.label == "skipped").sum()), exons_unchanged=int((g.label == "unchanged").sum()),
                windows_skipped=int((t.label == "skipped").sum()), windows_unchanged=int((t.label == "unchanged").sum()),
                bound_skipped=int((b.label == "skipped").sum()), bound_unchanged=int((b.label == "unchanged").sum()))
    return t, summ


tsum, rows, base = [], [], {}
nn = {}
sf0 = shifted("WX-2-43_vs_DMSO"); base["WX-2-43_vs_DMSO"] = sf0.mean()
for k, n in MN.items():
    r = load("WX-2-43_vs_DMSO", "real", k); cal = r.padj < 0.05
    nn[n] = (int(cal.sum()), float(sf0.reindex(cal[cal].index).fillna(False).mean()) if cal.any() else np.nan)
_, s0 = truth("WX-2-43_vs_DMSO"); tsum.append(s0)
rng = np.random.default_rng(0)
for name in ["WX-2-23_vs_WX-2-43", "PladB_vs_DMSO"]:
    t, s = truth(name); tsum.append(s)
    tr = t[t.enr_ctrl >= 1].set_index("window_id"); y = (tr.label == "skipped").astype(int).values
    ip, ineg = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    boots = [np.r_[rng.choice(ip, ip.size), rng.choice(ineg, ineg.size)] for _ in range(1000)]
    sfw = shifted(name); base[name] = sfw.mean()
    for k, n in MN.items():
        r = load(name, "real", k)
        pv = r.pvalue.clip(lower=1e-300); lfc = r.log2FC
        s_abs = (-np.log10(pv)).reindex(tr.index).fillna(0).values
        s_dec = (-np.sign(lfc) * -np.log10(pv)).reindex(tr.index).fillna(0).values
        cal = r.padj < 0.05; m = load(name, "mock_balanced", k)
        a = [roc_auc_score(y[bb], s_abs[bb]) for bb in boots]
        rows.append(dict(contrast=name, method=n, input=RES[k], calls=int(cal.sum()),
                         mock_calls=int((m.padj < 0.05).sum()) if m is not None else np.nan,
                         auroc_abs=roc_auc_score(y, s_abs), auroc_lo95=np.percentile(a, 2.5), auroc_hi95=np.percentile(a, 97.5),
                         auroc_decrease=roc_auc_score(y, s_dec),
                         call_rate_skipped=float(cal.reindex(tr.index[y == 1]).fillna(False).mean()),
                         call_rate_unchanged=float(cal.reindex(tr.index[y == 0]).fillna(False).mean()),
                         nearnull_calls=nn[n][0],
                         calls_in_shifted_feature=float(sfw.reindex(cal[cal].index).fillna(False).mean()) if cal.any() else np.nan,
                         nearnull_in_shifted=nn[n][1]))
pd.DataFrame(tsum).to_csv(f"{pre}_truth_summary.tsv", sep="\t", index=False)
pd.DataFrame(rows).to_csv(f"{pre}_score_truth.tsv", sep="\t", index=False, float_format="%.4g")
pd.DataFrame(dict(contrast=list(base), tested_windows_in_shifted_features=list(base.values()))).to_csv(
    f"{pre}_shifted_feature_baseline.tsv", sep="\t", index=False, float_format="%.4g")
print(pd.DataFrame(rows)[["contrast", "method", "calls", "mock_calls", "nearnull_calls", "auroc_abs", "calls_in_shifted_feature"]].round(3).to_string(index=False))
