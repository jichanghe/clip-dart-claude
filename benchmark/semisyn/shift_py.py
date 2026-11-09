"""Re-measure share shifts with clipdart.shiftcheck (validated estimator) -> shift/mixtures_py.json + summary."""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, '/home/claude/clip-dart-claude/src')
from clipdart.shiftcheck import share_shift, GRID
mix = {}; rows = []
for c in ['C1_real', 'C1_mock', 'C2_real', 'C2_mock']:
    L = pd.read_csv(f'shift/{c}/libs.tsv', sep='\t'); trt = (L.arm == 'trt').astype(int).values
    for lv in ['feature', 'window']:
        M = pd.read_csv(f'shift/{c}/{lv}.tsv.gz', sep='\t', index_col=0)
        r = share_shift(M[[l + '|a' for l in L.lib]].values, M[[l + '|b' for l in L.lib]].values, trt, ids=M.index, level=lv)
        r.table.to_csv(f'shift/{c}/{lv}_py.tsv.gz', sep='\t', index=False)
        mix[f'{c}/{lv}'] = dict(grid=GRID.tolist(), w=r.weights.tolist())
        rows.append(dict(contrast=c, **r.summary()))
json.dump(mix, open('shift/mixtures_py.json', 'w'), indent=1)
s = pd.DataFrame(rows); s.to_csv('shift/shift_summary_py.tsv', sep='\t', index=False); print(s.round(4).to_string(index=False))
