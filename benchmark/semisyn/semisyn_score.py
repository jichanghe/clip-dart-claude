"""Score every method on every semi-synthetic dataset.  usage: semisyn_score.py SEMISYN_DIR OUT_TSV"""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, '/home/claude/clip-dart-claude/benchmark')
from metrics import auroc, average_precision as auprc
root = Path(sys.argv[1]); rows = []
for d in sorted(root.glob('*/s*')):
    c = pd.read_csv(d / 'counts.tsv', sep='\t', usecols=lambda x: x == 'window_id' or '_IP_' in x)
    c = c[~c.window_id.str.startswith('PSEUDO|')]
    uni = pd.Index(c.window_id[c.drop(columns='window_id').sum(axis=1) >= 10])
    t = pd.read_csv(d / 'truth.tsv', sep='\t').set_index('window_id').loc[uni]
    y = t.is_db.to_numpy()
    cats = {'clean_null': ~(t.is_db | t.feature_decoy | t.window_decoy | t.expr_change).to_numpy(),
            'feature_decoy': t.feature_decoy.to_numpy(), 'window_decoy': t.window_decoy.to_numpy(),
            'expr_change': t.expr_change.to_numpy()}
    for f in sorted((d / 'out').glob('*.tsv')):
        m = f.stem
        r = pd.read_csv(f, sep='\t').drop_duplicates('window_id').set_index('window_id').reindex(uni)
        p = r.pvalue.to_numpy(float); padj = r.padj.to_numpy(float); lfc = r.log2FC.to_numpy(float)
        p1 = np.where(np.isfinite(p), p, 1.0); sc = -np.log10(np.clip(p1, 1e-300, 1))
        row = dict(contrast=d.parent.name, seed=d.name, method=m, n=len(uni), n_db=int(y.sum()),
                   auroc=auroc(sc, y), auprc=auprc(sc, y))
        for a in (0.05, 0.1):
            call = np.nan_to_num(padj, nan=1) < a
            row[f'calls_{a}'] = int(call.sum())
            row[f'fdp_{a}'] = float((call & ~y).sum() / max(call.sum(), 1))
            row[f'tpr_{a}'] = float((call & y).sum() / y.sum())
            # sign errors among true calls
            row[f'sign_err_{a}'] = float(((call & y) & (np.sign(lfc) != np.sign(t.true_lfc.to_numpy()))).sum() / max((call & y).sum(), 1))
        call = np.nan_to_num(padj, nan=1) < 0.1
        for k, msk in cats.items():
            row[f'fcr_{k}'] = float(call[msk].mean())        # false-call rate at BH 0.1
            row[f'p01_{k}'] = float((p1[msk] < 0.01).mean())
        rows.append(row)
pd.DataFrame(rows).to_csv(sys.argv[2], sep='\t', index=False)
print(pd.DataFrame(rows).groupby('method')[['auprc', 'fdp_0.1', 'tpr_0.1', 'fcr_clean_null', 'fcr_feature_decoy', 'fcr_window_decoy', 'fcr_expr_change']].mean().round(3).to_string())
