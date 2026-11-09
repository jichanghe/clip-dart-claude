"""CLIP-DART variants on one semi-synthetic dataset.  usage: semisyn_dart.py DATASET_DIR"""
import sys, time, json, resource
from pathlib import Path
import pandas as pd
sys.path.insert(0, '/home/claude/clip-dart-claude/src')
from clipdart import DartConfig, make_dataset, run_dart
d = Path(sys.argv[1])
c = pd.read_csv(d / 'counts.tsv', sep='\t', dtype={'window_id': str, 'gene_id': str}); s = pd.read_csv(d / 'samples.tsv', sep='\t')
ds = make_dataset(c, s, 'ctrl', 'trt')
bc = {'batch_col': 'line'} if 'line' in s.columns else {}
V = {'dart': dict(substrate_inference='posterior', reference='normal'), 'dart_robust_t': dict(substrate_inference='robust', reference='t'),
     'dart_robust_t_indep': dict(substrate_inference='robust', reference='t', pair_covariance=False)}
V['dart_feat'] = dict(substrate_group_col='feature_id')
V['dart_feat_pc'] = dict(substrate_group_col='feature_id', pair_covariance=True)
import os
if os.environ.get('VARIANTS'): V = {k: v for k, v in V.items() if k in os.environ['VARIANTS'].split(',')}
tm = {}
for k, kw in V.items():
    t0 = time.time(); r = run_dart(ds, DartConfig(**kw, **bc)).table; tm[k] = time.time() - t0
    r = r[~r.window_id.str.startswith('PSEUDO|')]
    r.rename(columns={'log2FC_binding': 'log2FC'})[['window_id', 'log2FC', 'pvalue', 'padj', 'substrate_window_weight']].to_csv(
        d / 'out' / f'{k}.tsv', sep='\t', index=False)
    print(d, k, int((r.padj < 0.05).sum()), round(tm[k], 1), flush=True)
tf = d / 'out' / 'dart_times.json'
old = json.load(open(tf)) if tf.exists() else {}
json.dump(old | tm, open(tf, 'w'))
