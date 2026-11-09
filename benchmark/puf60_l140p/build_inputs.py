"""Per-contrast competitor inputs from the slim export (real + balanced mock).
counts.tsv: tested windows (contrast IP sum >= 10) + pseudo-rows carrying the input reads of
the rest of each feature (IP = 0), so gene/feature input sums equal the all-window sums."""
import sys, pandas as pd, numpy as np
from pathlib import Path
src, out = Path(sys.argv[1]), Path(sys.argv[2])
ss = pd.read_csv(src/'samplesheet.tsv', sep='\t')
tw = pd.read_csv(src/'windows_tested_counts.tsv.gz', sep='\t')
fin = pd.read_csv(src/'input_sums_feature.tsv.gz', sep='\t', index_col=0)
ann = ['window_id','chr','start','end','strand','gene_id','gene_name','feature_type_top','feature_id']
for ctrl, case in [('WTV5','L140P')]:
    s = ss[ss.condition.isin([ctrl, case])].copy()
    s['lib'] = s.condition.map({ctrl:'control', case:'case'}) + '_' + s.assay.map({'IP':'IP','input':'IN'}) + '_rep' + s.replicate.astype(str)
    ip = s.srr[s.assay=='IP'].tolist(); inp = s.srr[s.assay=='input'].tolist()
    w = tw[tw[ip].sum(axis=1) >= 10]
    # residual input per feature (feature total minus tested windows of this contrast)
    feats = w.feature_id.unique()
    resid = fin.loc[feats, inp] - w.groupby('feature_id')[inp].sum().loc[feats]
    assert (resid.values >= 0).all()
    fg = w.drop_duplicates('feature_id').set_index('feature_id')
    pr = pd.DataFrame({'window_id': ['PSEUDO|'+f for f in feats], 'chr': 'chrPseudo', 'start': 0, 'end': 100,
                       'strand': '+', 'gene_id': fg.loc[feats,'gene_id'].values, 'gene_name': fg.loc[feats,'gene_name'].values,
                       'feature_type_top': 'NA', 'feature_id': feats})
    for c in ip: pr[c] = 0
    for c in inp: pr[c] = resid[c].values
    for name, swap in [('real', {}), ('mock_balanced', 'rep2')]:
        lib = dict(zip(s.srr, s.lib))
        if swap:
            lib = {k: (v.replace('control_','X_').replace('case_','control_').replace('X_','case_') if v.endswith('rep2') else v) for k, v in lib.items()}
        d = out/f'{ctrl}_vs_{case}'/name; d.mkdir(parents=True, exist_ok=True)
        full = pd.concat([w[ann + ip + inp], pr[ann + ip + inp]], ignore_index=True).rename(columns=lib)
        full.to_csv(d/'counts.tsv', sep='\t', index=False)
        smp = pd.DataFrame({'sample': sorted(lib.values())})
        smp['condition'] = smp['sample'].str.split('_').str[0].map({'control':'ctrl','case':'trt'})
        smp['assay'] = smp['sample'].str.split('_').str[1]
        smp['replicate'] = smp['sample'].str[-1].astype(int)
        smp.to_csv(d/'samples.tsv', sep='\t', index=False)
        print(ctrl, case, name, len(w), 'windows +', len(pr), 'pseudo rows')
