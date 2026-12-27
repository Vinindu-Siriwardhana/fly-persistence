"""Pilot runs: one side stimulated at a time, so left and right are SEPARATE simulations. ipsi/contra type rates; side vs map. Also runaway counts and seeds."""
import numpy as np,pandas as pd,json,itertools,glob,os,hashlib
g=np.random.default_rng(5); names=np.array(sorted(pd.read_csv("results/matched_types_conservative.csv").cell_type)); ix={t:i for i,t in enumerate(names)}; loc=np.load("results/audit/tr_meta.npz")["loc"]; base=~np.isin(names,loc); B=("fafb","banc","male")
S=json.load(open("data/derived/pilot/stimuli.json")); main=[s["type"] for s in S if s["arm"]=="main"]; hot=[s["type"] for s in S if s["arm"]=="fix"]
fs=glob.glob("data/derived/pilot/runs/*__none.npz"); L=[(os.path.basename(f)[:-4].split("__"),np.load(f)["late"]) for f in fs]; q=[(p,(l>1e5)) for p,l in L if p[1] in main]
inh=[(p,r) for p,r in q if p[4]=="inh"]; print("pilot main",len(q),"any-trial runaway",sum(r.any() for p,r in q),"| inh",sum(r.any() for p,r in inh),len(inh),"| inh gain<=1",sum(r.any() for p,r in inh if float(p[6])<=1),sum(1 for p,r in inh if float(p[6])<=1),"| frac",sum(r.any() for p,r in q if p[5]=="frac"),sum(1 for p,r in q if p[5]=="frac"))
def share(u,v,K,m):
    u,v=u[m],v[m]
    if min((u>=5).sum(),(v>=5).sum())<K: return np.nan
    return np.mean([len(np.intersect1d(np.argsort(-(u+g.random(len(u))*1e-6))[:K],np.argsort(-(v+g.random(len(u))*1e-6))[:K]))/K for _ in range(10)])
def ci(x): x=np.asarray(x); b=x[g.integers(0,len(x),(10000,len(x)))].mean(1); return "%.2f [%.2f,%.2f]"%(x.mean(),*np.percentile(b,[2.5,97.5]))
def go(types,cond,K,lab,both):
    rows=[]
    for t in types:
        H={}
        for b in B:
            for s in("left","right"):
                z=np.load(f"data/derived/pilot/runs/{b}__{t}__{s}__{cond}.npz")
                if (z["late"]>1e5).any(): continue
                r=z["R"].mean(0); r=np.nan_to_num(r).copy(); r[:,ix[t]]=0; H[b,s]=r.reshape(-1) if both else r[0]
        m=np.tile(base,2) if both else base
        for b in B:
            if (b,"left") in H and (b,"right") in H: rows.append((t,"side",share(H[b,"left"],H[b,"right"],K,m)))
        for a,b in itertools.combinations(B,2):
            for s in("left","right"):
                for s2 in("left","right"):
                    if (a,s) in H and (b,s2) in H: rows.append((t,"map_sameside" if s==s2 else "map_cross",share(H[a,s],H[b,s2],K,m)))
    d=pd.DataFrame(rows,columns=["t","w","s"]).dropna(); p=d.groupby(["t","w"]).s.mean().unstack()
    if p.shape[1]<3: print(lab,"insufficient"); return
    p=p.dropna(); 
    if len(p)<3: print(lab,"n",len(p)); return
    mm=(p.map_sameside+p.map_cross)/2; print(lab,"n",len(p),"side",ci(p.side),"map same side",ci(p.map_sameside),"map cross",ci(p.map_cross),"diff",ci(p.side-mm),"lower",int((mm<p.side).sum()))
for both in(False,True):
    for K in(5,10):
        for c in("1__inh__raw__1.0__none","1__inh__raw__0.7__none","1__inh__frac__1.4__none","5__inh__raw__1.0__none"): go(main,c,K,f"{'ipsi+contra' if both else 'ipsi'} top{K} {c}",both)
        go(hot,"1__inh__raw__1.0__removed",K,f"{'ipsi+contra' if both else 'ipsi'} hot removed top{K}",both)
# seeds across all smell/taste/pilot runs
R=[os.path.basename(f)[:-4].split("__") for f in glob.glob("data/derived/topk/runs/*.npz")]; tags=[f"{b}__{t}__{f}__{float(gg)}test" for b,gg,t,f in R]
X=[os.path.basename(f)[:-4].split("__") for f in glob.glob("data/derived/topk/taste/*.npz")]; tags+=[f"{b}__{t}__none__{float(gg)}maptest" for b,gg,t in X]
s=[int.from_bytes(hashlib.md5(k.encode()).digest()[:4],"little") for k in tags]; print("seeds",len(s),"unique",len(set(s)))
