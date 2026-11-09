"""Score every method on PUF60 WT vs L140P against two truths that do not come from the eCLIP counts.

usage: python3 -I score_truth.py <comp dir with real/ and mock_balanced/> <truth_rmats.tsv> <features_v5.pkl> <out.tsv>

1. RNA-seq truth (truth_rmats.py): 3'SS windows of exons skipped in L140P (positives) vs of unchanged exons (negatives),
   restricted to windows wild-type PUF60 binds (enr_wt >= 1). Expected: binding decreases more at positives.
   AUROC of the decrease score -sign(log2FC) * -log10(p) (untested windows score 0); call rates at padj < 0.05.
2. Sequence truth: windows whose 3' end lies within 50 nt upstream of a 3'SS, with a pyrimidine run >= 10 nt and wild-type
   binding (enr_wt >= 1) = PUF60 polypyrimidine-tract sites. Share of decreased and of increased calls that are such sites,
   against their share of all tested windows.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

comp, truthf, featf, outf = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
M = {"nbglm_window": "NB GLM (window)", "nbglm_feature": "NB GLM (feature)", "nbglm_gene": "NB GLM (gene)",
     "flipper_INg": "Flipper INg (gene)", "flipper_INf": "Flipper INf (feature)", "edger_int": "edgeR interaction (window)",
     "deseq2_int_paired": "DESeq2 paired (window)", "dewseq": "DEWSeq (window, one-sided)", "dart": "CLIP-DART v0.1",
     "dart_robust_t_indep": "CLIP-DART v0.2", "dart_feat": "CLIP-DART v0.2, feature-grouped"}
truth = pd.read_csv(truthf, sep="\t")
truth = truth[truth.enr_wt >= 1].set_index("window_id")
y = (truth.label == "skipped").astype(int)
f = pd.read_pickle(featf).set_index("window_id")
tested = pd.read_csv(comp / "real" / "counts.tsv", sep="\t", usecols=["window_id"], dtype=str).window_id
tested = tested[~tested.str.startswith("PSEUDO|")]
ft = f.loc[f.index.intersection(tested)]
site = (ft.ss3_up == 1) & (ft.Y_run >= 10) & (ft.enr_wt >= 1)
base = site.mean()
rows = []
for k, name in M.items():
    p = comp / "real" / "out" / f"{k}.tsv"
    if not p.exists():
        continue
    r = pd.read_csv(p, sep="\t", dtype={"window_id": str}).drop_duplicates("window_id").set_index("window_id")
    lfc = r["log2FC"] if "log2FC" in r else r.iloc[:, 0]
    pv = r.pvalue.clip(lower=1e-300)
    score = (-np.sign(lfc) * -np.log10(pv)).reindex(truth.index).fillna(0.0)
    called = r.padj < 0.05
    dec = called & (lfc < 0); inc = called & (lfc > 0)
    dpos = dec.reindex(truth.index[y == 1]).fillna(False).mean()
    dneg = dec.reindex(truth.index[y == 0]).fillna(False).mean()
    mk = comp / "mock_balanced" / "out" / f"{k}.tsv"
    mock = int((pd.read_csv(mk, sep="\t", usecols=["padj"]).padj < 0.05).sum()) if mk.exists() else np.nan
    sd = site.reindex(dec[dec].index).fillna(False).mean() if dec.any() else np.nan
    si = site.reindex(inc[inc].index).fillna(False).mean() if inc.any() else np.nan
    rows.append(dict(method=name, calls=int(called.sum()), decreased=int(dec.sum()), increased=int(inc.sum()), mock_calls=mock,
                     auroc_skipped_vs_unchanged=roc_auc_score(y, score), dec_rate_skipped=dpos, dec_rate_unchanged=dneg,
                     dec_rate_ratio=dpos / dneg if dneg > 0 else np.nan, ppt_share_dec=sd, ppt_share_inc=si,
                     ppt_enrich_dec=sd / base if base > 0 else np.nan))
    rows[-1]["_score"] = score.values
raw = (truth.enr_l140p - truth.enr_wt)
rows.append(dict(method="raw enrichment change (no test, reference)", auroc_skipped_vs_unchanged=roc_auc_score(y, -raw),
                 _score=-raw.values))
rng = np.random.default_rng(0)
yv = y.values; ip, ineg = np.flatnonzero(yv == 1), np.flatnonzero(yv == 0)
boots = [np.r_[rng.choice(ip, ip.size), rng.choice(ineg, ineg.size)] for _ in range(1000)]
for r in rows:                                   # stratified bootstrap over truth windows, 1000 resamples
    s = r.pop("_score"); a = [roc_auc_score(yv[b], s[b]) for b in boots]
    r["auroc_lo95"], r["auroc_hi95"] = np.percentile(a, [2.5, 97.5])
t = pd.DataFrame(rows)
t.to_csv(outf, sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250)
print(f"truth windows (WT-bound): {int(y.sum())} skipped, {int((1 - y).sum())} unchanged; PPT-site share of tested windows {base:.4f}")
print(t.round(3).to_string(index=False))
