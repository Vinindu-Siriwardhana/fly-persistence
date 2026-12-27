import numpy as np,pandas as pd,json
g=np.random.default_rng(3)
def ci(x,n=100000): x=np.asarray(x); b=x[g.integers(0,len(x),(n,len(x)))].mean(1); return "%.4f [%.4f,%.4f]"%(x.mean(),*np.percentile(b,[2.5,97.5]))
for b in("fafb","banc","male"):
    d=pd.read_csv(f"results/fix-topk/calibration_{b}.csv"); print(b,"calib trials' worst by gain/fix, n inputs >50k:"); x=d.assign(h=d.worst_trial>5e4).pivot_table(index="fix",columns="gain",values="h",aggfunc="sum"); print(x.to_string()); 
    if b=="male": print(d[(d.gain==1.4)].pivot(index="type",columns="fix",values="worst_trial").round(0).to_string()); print("max worst gain1.2",d[d.gain==1.2].worst_trial.max(),"1.0",d[d.gain==1.0].worst_trial.max())
o=pd.read_csv("results/audit/a1_pairs_main.csv"); w=pd.read_csv("results/audit/a1_runs_main.csv").set_index(["map","type","fix"]).worst; q=o[o.pair=="removed|match"].copy(); q["ok"]=[max(w[m,t,"removed"],w[m,t,"match"])<=5e4 for m,t in zip(q["map"],q.type)]; q=q[q.ok]; c=q.groupby("type").size(); S=c.index[c==3]
for b in("fafb","banc","male"): e=q[(q["map"]==b)&q.type.isin(S)]; print("primary at 50k threshold",b,len(e),ci(e.ex),"within1.5x",round(e.ratio.between(1/1.5,1.5).mean(),2))
# pilot variance groups, own code
names=np.array(sorted(pd.read_csv("results/matched_types_conservative.csv").cell_type)); main=[s["type"] for s in json.load(open("data/derived/pilot/stimuli.json")) if s["arm"]=="main"]; DS=("fafb","banc","male")
def grp(Y): # trials x 6 datasides x models x readouts
    m=Y.mean(0,dtype=float); s2=(Y.var(0,ddof=1,dtype=float)/3).mean((0,1)); a,b=m.shape[:2]; gm=m.mean((0,1)); A=((m.mean(1)-gm)**2).sum(0)*b-(a-1)*s2; B=((m.mean(0)-gm)**2).sum(0)*a-(b-1)*s2; T=((m-gm)**2).sum((0,1))-(a*b-1)*s2; return A.sum()/T.sum(),B.sum()/T.sum()
R={"all":[], "inh g<=1":[]}
for t in main:
    C=[(th,gl,sc,ga) for th in(1,5) for gl in("inh","exc") for sc in("raw","frac") for ga in(.7,1.0,1.4)]
    X=np.array([[np.load(f"data/derived/pilot/runs/{b}__{t}__{s}__{th}__{gl}__{sc}__{ga}__none.npz")["R"].reshape(3,-1) for th,gl,sc,ga in C] for b in DS for s in("left","right")],np.float32).transpose(2,0,1,3); X=np.nan_to_num(X); k=np.flatnonzero(names==t)[0]; X[...,[k,k+len(names)]]=0
    for lab,sel in(("all",list(range(24))),("inh g<=1",[i for i,c in enumerate(C) if c[1]=="inh" and c[3]<=1])):
        Z=X[:,:,sel]; act=((Z.mean(0)>=5).mean((0,1))>=.05); 
        if act.sum()>=5: R[lab].append(grp(np.log1p(Z[...,act])))
for k,v in R.items(): v=np.array(v); print("pilot",k,"n",len(v),"data-only %.3f modelling-only %.3f"%tuple(v.mean(0)))
f=pd.read_csv("results/pilot/runs_fix.csv"); print(f.assign(r=f.runaway>0).groupby(["fix","dataset"]).r.sum().unstack())
