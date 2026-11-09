"""Semi-synthetic benchmark on real PUF60 counts.

Base: balanced mock arms of one contrast (each arm = one lysate of each cell line), so the
expected binding change is 0 everywhere.  A random subset of genes is kept.  Known signal is
planted by binomial thinning (never adding reads):
  * binding changes (truth): IP of one arm thinned by 2^-m, m ~ U(0.8, 3); input untouched.
    Drawn in 10% of bound windows (enrichment > 1) and 1% of the rest; half gains, half losses.
  * feature decoys (no binding change): IP and input of every window of a feature (exon/intron,
    including its untested windows) thinned together in one arm by 2^-U(1,3); 4% of features.
  * window decoys (no binding change): IP and input of single windows, 2% of windows, 2^-U(1,3).
  * expression changes (no binding change): all IP and input of 10% of genes, 2^-U(0.5,2).
usage: semisyn_build.py SLIM_DIR FEATURES_PKL OUTDIR CTRL CASE SEED GENE_FRAC [PLANT=1] [DECOY=rate:0.04,0.02]
DECOY=rate:F,W -> F of features / W of windows shifted by 2^-U(1,3);
DECOY=measured:MIXJSON:FEATKEY:WINKEY -> every feature and window gets a share shift drawn from the
  deconvolved input-only mixture measured between real cell lines (shift/mixtures.json).
CTRL=CASE=all4: 4 vs 4 base, replicate 1 of every cell line vs replicate 2 (same lines in both arms).
"""
import sys, numpy as np, pandas as pd
from pathlib import Path
src, fpk, out = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
ctrl, case, seed, gfrac = sys.argv[4], sys.argv[5], int(sys.argv[6]), float(sys.argv[7])
rng = np.random.default_rng(seed)
plant = len(sys.argv) < 9 or sys.argv[8] == '1'
decoy = sys.argv[9] if len(sys.argv) > 9 else 'rate:0.04,0.02'
ss = pd.read_csv(src / 'samplesheet.tsv', sep='\t')
if ctrl == 'all4':
    s = ss[ss.use == 1].copy()
    arm = np.where(s.replicate == 1, 'control', 'case')
    lines = sorted(s.condition.unique()); rep = s.condition.map({l: i + 1 for i, l in enumerate(lines)}).to_numpy()
else:
    s = ss[ss.condition.isin([ctrl, case])].copy()
    # balanced mock: arm 'control' = ctrl rep1 + case rep2, arm 'case' = case rep1 + ctrl rep2 (lysate pairs kept)
    arm = np.where((s.condition == ctrl) == (s.replicate == 1), 'control', 'case')
    rep = np.where(s.replicate == 1, 1, 2)
s['lib'] = [f'{a}_{"IP" if x == "IP" else "IN"}_rep{r}' for a, x, r in zip(arm, s.assay, rep)]
ip = s.srr[s.assay == 'IP'].tolist(); inp = s.srr[s.assay == 'input'].tolist()
tw = pd.read_csv(src / 'windows_tested_counts.tsv.gz', sep='\t')
w = tw[tw[ip].sum(axis=1) >= 10].copy()
genes = w.gene_id.unique()
keepg = set(rng.choice(genes, int(gfrac * genes.size), replace=False))
w = w[w.gene_id.isin(keepg)].reset_index(drop=True)
fin = pd.read_csv(src / 'input_sums_feature.tsv.gz', sep='\t', index_col=0)
feats = w.feature_id.unique()
resid = fin.loc[feats, inp] - w.groupby('feature_id')[inp].sum().loc[feats]
fg = w.drop_duplicates('feature_id').set_index('feature_id')
pr = pd.DataFrame({'window_id': ['PSEUDO|' + f for f in feats], 'chr': 'chrPseudo', 'start': 0, 'end': 100, 'strand': '+',
                   'gene_id': fg.loc[feats, 'gene_id'].values, 'gene_name': fg.loc[feats, 'gene_name'].values,
                   'feature_type_top': 'NA', 'feature_id': feats})
for c in ip: pr[c] = 0
for c in inp: pr[c] = resid[c].values
ann = ['window_id', 'chr', 'start', 'end', 'strand', 'gene_id', 'gene_name', 'feature_type_top', 'feature_id']
full = pd.concat([w[ann + ip + inp], pr[ann + ip + inp]], ignore_index=True)
nw, n = len(w), len(full)
isw = np.r_[np.ones(nw, bool), np.zeros(n - nw, bool)]
libarm = dict(zip(s.srr, arm))
ipc = np.array([libarm[c] == 'case' for c in ip]); inc = np.array([libarm[c] == 'case' for c in inp])
Fip = np.ones((n, len(ip))); Fin = np.ones((n, len(inp)))

def thin(rows, f, arm_case, ip_too=True, in_too=True):
    """rows: bool mask; f: per-row factor; arm_case: per-row bool (thin the case arm if True)."""
    r = np.where(rows)[0]
    for M, iscase, on in ((Fip, ipc, ip_too), (Fin, inc, in_too)):
        if not on: continue
        sel = (arm_case[r][:, None] == iscase[None, :])
        M[r] = np.where(sel, M[r] * f[r][:, None], M[r])

feat = pd.read_pickle(fpk).set_index('window_id')
enr = feat['enr'].reindex(full.window_id).to_numpy()
bound = isw & (np.nan_to_num(enr, nan=-9) > 1)
# truth: binding change
db = plant & isw & (rng.random(n) < np.where(bound, 0.10, 0.01))
m = rng.uniform(0.8, 3.0, n); gain = rng.random(n) < 0.5
lfc = np.where(db, np.where(gain, m, -m), 0.0)
# gain in case = thin control IP; loss = thin case IP
thin(db, 2.0 ** -m, ~gain, in_too=False)
# substrate (share) decoys
fids = full.feature_id.to_numpy()
def draw_mix(mix, size):
    g, w = np.asarray(mix['grid']), np.asarray(mix['w']); w = w / w.sum()
    return rng.normal(0, g[rng.choice(g.size, size, p=w)])
if decoy.startswith('rate:'):
    fr_f, fr_w = map(float, decoy[5:].split(','))
    fsel = set(rng.choice(feats, int(fr_f * feats.size * plant), replace=False))
    th_f = {f: rng.uniform(1, 3) * (1 if rng.random() < 0.5 else -1) for f in fsel}
    th_w = np.where(plant & isw & (rng.random(n) < fr_w), rng.uniform(1, 3, n) * np.where(rng.random(n) < 0.5, 1, -1), 0.0)
else:
    import json
    _, mj, fk, wk = decoy.split(':'); M = json.load(open(mj))
    th_f = dict(zip(feats, draw_mix(M[fk], feats.size) * plant))
    th_w = np.where(isw, draw_mix(M[wk], n) * plant, 0.0)
tf = np.array([th_f.get(f, 0.0) for f in fids])
# positive theta: share higher in case -> thin control arm; negative -> thin case arm
thin(tf != 0, 2.0 ** -np.abs(tf), tf < 0)
thin(th_w != 0, 2.0 ** -np.abs(th_w), th_w < 0)
fdec = np.abs(tf) >= 0.5; wdec = np.abs(th_w) >= 0.5
# expression changes
gids = full.gene_id.to_numpy(); ug = np.unique(gids)
gsel = set(rng.choice(ug, int(0.10 * ug.size * plant), replace=False))
gpar = {g: (2.0 ** -rng.uniform(0.5, 2), rng.random() < 0.5) for g in gsel}
gex = np.array([g in gsel for g in gids])
gf = np.array([gpar[g][0] if g in gsel else 1.0 for g in gids]); ga = np.array([gpar[g][1] if g in gsel else False for g in gids])
thin(gex, gf, ga)
Y_ip = rng.binomial(full[ip].to_numpy(np.int64), Fip); Y_in = rng.binomial(full[inp].to_numpy(np.int64), Fin)
full[ip] = Y_ip; full[inp] = Y_in
out.mkdir(parents=True, exist_ok=True)
full.rename(columns=dict(zip(s.srr, s.lib))).to_csv(out / 'counts.tsv', sep='\t', index=False)
smp = pd.DataFrame({'sample': sorted(s.lib)})
smp['condition'] = smp['sample'].str.split('_').str[0].map({'control': 'ctrl', 'case': 'trt'})
smp['assay'] = smp['sample'].str.split('_').str[1]
smp['replicate'] = smp['sample'].str.split('rep').str[-1].astype(int)
if ctrl == 'all4':
    smp['line'] = 'L' + smp['replicate'].astype(str)   # cell line = blocking factor
smp.to_csv(out / 'samples.tsv', sep='\t', index=False)
t = pd.DataFrame({'window_id': full.window_id, 'is_db': db, 'theta_feature': tf, 'theta_window': th_w, 'true_lfc': lfc, 'feature_decoy': fdec & ~db,
                  'window_decoy': wdec & ~db, 'expr_change': gex & ~db, 'bound': bound})[isw]
t.to_csv(out / 'truth.tsv', sep='\t', index=False)
print(out, f'{nw} windows + {n - nw} pseudo rows; db {db.sum()}, feature-decoy windows {(fdec & isw).sum()}, '
      f'window decoys {wdec.sum()}, expr-change windows {(gex & isw).sum()}')
