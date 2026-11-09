"""Input-only share-shift matrices. usage: shift_prep.py CTRL CASE MODE(real|mock) OUTDIR
feature level: feature vs rest-of-gene; window level: window vs rest-of-feature (input libraries only)."""
import sys, numpy as np, pandas as pd
from pathlib import Path
ctrl, case, mode, out = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4]); out.mkdir(parents=True, exist_ok=True)
src = Path('raw/GSE280899_slim'); ss = pd.read_csv(src / 'samplesheet.tsv', sep='\t')
s = ss[(ss.assay == 'input') & ss.condition.isin([ctrl, case])].copy()
if mode == 'real': s['arm'] = np.where(s.condition == ctrl, 'ctrl', 'trt')
else: s['arm'] = np.where((s.condition == ctrl) == (s.replicate == 1), 'ctrl', 'trt')
libs = s.srr.tolist()
fe = pd.read_csv(src / 'input_sums_feature.tsv.gz', sep='\t', index_col=0)[libs]
ge = pd.read_csv(src / 'input_sums_gene.tsv.gz', sep='\t', index_col=0)[libs]
g_of_f = fe.index.str.split(':').str[0]
rest = ge.reindex(g_of_f).to_numpy() - fe.to_numpy()
ok = (fe.sum(1).to_numpy() >= 20) & (np.nan_to_num(rest).sum(1) >= 20) & np.isfinite(rest).all(1)
F = pd.concat([fe[ok].add_suffix('|a'), pd.DataFrame(rest[ok], index=fe.index[ok], columns=[c + '|b' for c in libs])], axis=1).astype(int)
F.to_csv(out / 'feature.tsv.gz', sep='\t')
w = pd.read_csv(src / 'windows_tested_counts.tsv.gz', sep='\t', usecols=['window_id', 'feature_id'] + libs).set_index('window_id')
fr = fe.reindex(w.feature_id).to_numpy() - w[libs].to_numpy()
ok = (w[libs].sum(1).to_numpy() >= 10) & (np.nan_to_num(fr).sum(1) >= 20) & np.isfinite(fr).all(1) & (np.nan_to_num(fr) >= 0).all(1)
W = pd.concat([w.loc[ok, libs].add_suffix('|a'), pd.DataFrame(fr[ok], index=w.index[ok], columns=[c + '|b' for c in libs])], axis=1).astype(int)
W.to_csv(out / 'window.tsv.gz', sep='\t')
pd.DataFrame({'lib': libs, 'arm': s.arm.values}).to_csv(out / 'libs.tsv', sep='\t', index=False)
print(out, 'features', len(F), 'windows', len(W))
