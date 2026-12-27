"""Primary test and design checks from the saved pair table. usage: topk_primary.py main|common"""
import sys,numpy as np,pandas as pd
part=sys.argv[1]; r=pd.read_csv(f"results/fix-topk/pairs_{part}.csv")
def ci(x): x=np.asarray(x,float); g=np.random.default_rng(1); z=x[g.integers(0,len(x),(10000,len(x)))].mean(1); return x.mean(),*np.percentile(z,[2.5,97.5])
for k in ("all10","all20","all50","indirect20","output10"): r["ex_"+k]=(r["wA_"+k]+r["wB_"+k])/2-r["bt_"+k]
def block(pair,only=None):
    P=r[r.pair==pair]; ok=P.pivot(index="type",columns="map",values="ok"); S=ok.index[ok.all(axis=1)]; print(f"\n{pair}: countable in all three maps {len(S)}")
    for b in ("fafb","banc","male"):
        p=P[(P["map"]==b)&P.type.isin(S)]
        if len(p)<3: continue
        print(" ",b,"n",len(p),"within %.2f / %.2f, between %.2f"%tuple(p[["wA_all20","wB_all20","bt_all20"]].mean()),"| excess %.3f [%.3f, %.3f]"%ci(p.ex_all20),"| max input %.2f"%p.ex_all20.max(),"| spike ratio median %.2f, within 1.5x %.0f%%"%(p.spike_ratio.median(),100*p.spike_ratio.between(1/1.5,1.5).mean()))
for q in ("removed|tire_match","removed|tire_std","removed|flipped","flipped|tire_match"): block(q)
