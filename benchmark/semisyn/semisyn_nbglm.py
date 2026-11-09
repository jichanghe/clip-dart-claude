"""Paired NB GLM (lysate intercepts + IP + IP x case, EB dispersions, poscounts MOR) at
window / feature / gene input resolution.  usage: semisyn_nbglm.py DATASET_DIR NBGLM_SCRIPTS_DIR"""
import sys, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import norm
d = Path(sys.argv[1]); sys.path.insert(0, sys.argv[2])
from dart_nbglm import fit_arm, size_factors_poscounts
c = pd.read_csv(d / 'counts.tsv', sep='\t', low_memory=False); smp = pd.read_csv(d / 'samples.tsv', sep='\t')
ipn = smp['sample'][smp.assay == 'IP'].tolist(); inn = smp['sample'][smp.assay == 'IN'].tolist()
win = ~c.window_id.str.startswith('PSEUDO|')
names = ipn + inn
case = np.array([x.startswith('case') for x in names], float); isip = np.array([x in ipn for x in names], float)
lys = [x.split('_')[0] + x.split('rep')[-1] for x in names]
L = np.column_stack([[l == lv for l in lys] for lv in sorted(set(lys))]).astype(float)
blk = np.array([int(x.split('rep')[-1]) for x in names])
if 'line' in smp.columns and blk.max() > 2:     # blocked 4 vs 4 design: IP x cell-line terms
    B = np.column_stack([(blk == b) * isip for b in sorted(set(blk))[1:]]).astype(float)
    X = np.column_stack([L, isip, B, case * isip])
else:
    X = np.column_stack([L, isip, case * isip])
k = X.shape[1] - 1
w = c[win].reset_index(drop=True)
for lvl, key in [('window', None), ('feature', 'feature_id'), ('gene', 'gene_id')]:
    IN = w[inn].to_numpy(float) if key is None else c.groupby(key)[inn].sum().loc[w[key]].to_numpy(float)
    Y = np.column_stack([w[ipn].to_numpy(float), IN])
    sf = size_factors_poscounts(Y, rows=Y.sum(axis=1) > 0)
    f = fit_arm(Y, X, sf, coef=k, unpenalized=tuple(range(k)))
    ok = f.converged & np.isfinite(f.beta) & np.isfinite(f.se) & (f.se > 0)
    p = np.where(ok, 2 * norm.sf(np.abs(f.beta / np.where(ok, f.se, 1))), np.nan)
    padj = np.full(p.size, np.nan); g = np.isfinite(p)
    from statsmodels.stats.multitest import multipletests
    padj[g] = multipletests(p[g], method='fdr_bh')[1]
    pd.DataFrame({'window_id': w.window_id, 'log2FC': f.beta, 'pvalue': p, 'padj': padj}).to_csv(
        d / 'out' / f'nbglm_{lvl}.tsv', sep='\t', index=False)
    print(d, lvl, int(np.nansum(padj < 0.05)), flush=True)
