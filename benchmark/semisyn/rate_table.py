import pandas as pd, sys
rates={"0%":"semisyn_r0_scores.tsv","1%":"semisyn_r1_scores.tsv","4/2%":"semisyn_scores.tsv","measured":"semisyn_measpy_scores.tsv"}
frames=[]
for k,f in rates.items():
    d=pd.read_csv(f,sep="\t"); d=d[d.contrast=="all4"] if "contrast" in d else d
    d["rate"]=k; frames.append(d)
d=pd.concat(frames)
d.to_csv("semisyn_decoyrate_all_v2.tsv",sep="\t",index=False)
g=d.groupby(["method","rate"]).agg(n_seeds=("seed","nunique"),calls=("calls_0.1","mean"),fdp=("fdp_0.1","mean"),fdp_sd=("fdp_0.1","std"),tpr=("tpr_0.1","mean"),auprc=("auprc","mean"))
g.to_csv("semisyn_decoyrate_summary_v2.tsv",sep="\t")
pd.set_option("display.width",200)
for m in ["fdp","tpr","auprc","calls","n_seeds"]:
    print(m); print(g[m].unstack()[list(rates)].round(3).to_string())
