"""Per-window sequence/annotation features + pooled IP-over-input enrichment for all tested windows."""
import pandas as pd, numpy as np, re
import sys; src=sys.argv[1]; seqf=sys.argv[2]; outf=sys.argv[3]
tw=pd.read_csv(f'{src}/windows_tested_counts.tsv.gz',sep='\t')
sq=pd.read_csv(seqf,sep='\t')
assert (sq.window_id.values==tw.window_id.values).all()
ss=pd.read_csv(f'{src}/samplesheet.tsv',sep='\t')
seq=sq.seq.str.upper()
f=pd.DataFrame({'window_id':tw.window_id})
f['U']=seq.str.count('T')/seq.str.len()
f['GC']=(seq.str.count('G')+seq.str.count('C'))/seq.str.len()
f['maxU']=seq.map(lambda s: max((len(m) for m in re.findall('T+',s)),default=0))
f['Y_run']=seq.map(lambda s: max((len(m) for m in re.findall('[CT]+',s)),default=0))
f['TTTT']=seq.str.count('TTTT')
f['exon']=(tw.feature_type_top=='EXON').astype(int)
# signed distance (transcript orientation) from window 3' end to the nearest downstream 3' splice site
sp=pd.read_csv(f'{src}/splice_sites.tsv.gz',sep='\t'); s3=sp[sp.type=='ss3']
dist=np.full(len(tw),np.inf)
for (c,st),g in tw.groupby(['chr','strand']):
    p=np.sort(s3[(s3.chr==c)&(s3.strand==st)].pos0.values)
    if not len(p): continue
    if st=='+':
        e=g.end.values-1; i=np.searchsorted(p,e,side='left'); ok=i<len(p)
        d=np.full(len(g),np.inf); d[ok]=p[i[ok]]-e[ok]
    else:
        e=g.start.values; i=np.searchsorted(p,e,side='right')-1; ok=i>=0
        d=np.full(len(g),np.inf); d[ok]=e[ok]-p[i[ok]]
    dist[g.index.values]=d
f['d_ss3']=dist            # 0 = window ends at/over the 3'SS; small positive = just upstream (polypyrimidine tract region)
f['ss3_up']=((dist>=0)&(dist<=50)).astype(int)   # window's 3' end within 50 nt upstream of a 3'SS (or covering it)
ipc=ss.srr[ss.assay=='IP'].tolist(); inc=ss.srr[ss.assay=='input'].tolist()
lt=pd.read_csv(f'{src}/library_totals.tsv',sep='\t').set_index('srr').total_in_windows
cpm=lambda cols: (tw[cols]/lt[cols]*1e6).mean(axis=1)
f['enr']=np.log2((cpm(ipc)+0.05)/(cpm(inc)+0.05))
f['ipcpm']=cpm(ipc)
ss=ss[ss.use==1]
for tag,cond in (('wt','WTV5'),('l140p','L140P'),('endo',None)):
    s=ss[ss.condition==cond] if cond else ss[ss.title.str.startswith('endogenous')]
    a=s.srr[s.assay=='IP'].tolist(); b=s.srr[s.assay=='input'].tolist()
    f['enr_'+tag]=np.log2((cpm(a)+0.05)/(cpm(b)+0.05)); f['ipcpm_'+tag]=cpm(a)
f.to_pickle(outf)
print(f.describe().T.round(3))
