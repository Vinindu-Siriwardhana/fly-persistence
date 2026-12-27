import numpy as np,pandas as pd,itertools,sys
M=np.load("results/audit/tr_meta.npz"); names=M["names"]; nT=len(names); ix={t:i for i,t in enumerate(names)}; base=~np.isin(names,M["loc"]); BS=("fafb","banc","male"); D={};W={}
for b in BS:
    z=np.load(f"results/audit/tr_{b}.npz"); 
    for j,k in enumerate(z["K"]): D[b,k]=(z["T"],j); W[b,k]=z["W"][j]
    globals()["V_"+b]=z["V"]
CN={b:M[b].astype(float) for b in BS}; g=np.random.default_rng(99); G={"main":dict(fafb="1.4",banc="0.7",male="1.4"),"1.0":dict.fromkeys(BS,"1.0"),"1.4":dict.fromkeys(BS,"1.4")}
def rates(b,k,tr,side):
    T,j=D[b,k]; v=np.zeros(nT); x=globals()["V_"+b][j][tr].mean(0); v[T]=x.sum(1) if side is None else x[:,side]; return v/np.maximum(CN[b].sum(1) if side is None else CN[b][:,side],1)
def share(u,v,K,mask):
    u,v=u[mask],v[mask]
    if min((u>=5).sum(),(v>=5).sum())<K: return np.nan
    r=[]
    for _ in range(10): a=np.argsort(-(u+g.random(len(u))*1e-7))[:K]; b=np.argsort(-(v+g.random(len(u))*1e-7))[:K]; r.append(len(np.intersect1d(a,b))/K)
    return np.mean(r)
def ci(x): x=np.asarray(x); b=x[g.integers(0,len(x),(10000,len(x)))].mean(1); return "%.2f [%.2f,%.2f]"%(x.mean(),*np.percentile(b,[2.5,97.5]))
al=np.arange(10)
def table(part,fixes,inputs,K,mask=base,half=False,tmask=None):
    gg=G[part]; rows=[]
    for t in inputs:
        m=mask.copy(); m[ix[t]]=False
        if tmask is not None: m&=tmask(t)
        key=lambda b,f:gg[b]+"|"+t+"|"+f; ok=lambda b,f:(b,key(b,f)) in D and W[b,key(b,f)]<=1e5; R={}
        for b in BS:
            for f in fixes:
                if not ok(b,f): continue
                k=key(b,f); p=g.permutation(10); R[b,f]=[rates(b,k,al,None),rates(b,k,al,0),rates(b,k,al,1)]
                rows+=[(t,"repeat",b,f,share(rates(b,k,p[:5],None),rates(b,k,p[5:],None),K,m)),(t,"side",b,f,share(R[b,f][1],R[b,f][2],K,m))]
            for f,h in itertools.combinations(fixes,2):
                if (b,f) in R and (b,h) in R: rows.append((t,"fix",b,f+"/"+h,share(R[b,f][0],R[b,h][0],K,m)))
        for a,b in itertools.combinations(BS,2):
            for f in fixes:
                if (a,f) in R and (b,f) in R: rows.append((t,"map",a+"/"+b,f,share(R[a,f][0],R[b,f][0],K,m) if not half else np.mean([share(R[a,f][i],R[b,f][j],K,m) for i in(1,2) for j in(1,2)])))
    return pd.DataFrame(rows,columns="type what where fix sh".split()).dropna()
def summ(d,lab,show=True):
    q=d.groupby(["type","what"]).sh.mean().unstack(); q=q[[c for c in("repeat","fix","side","map") if c in q]].dropna(); 
    if len(q)<3: print(lab,"n",len(q)); return q
    print(lab,"n",len(q)," ".join(f"{c} {ci(q[c])}" for c in q),"| side-map",ci(q.side-q["map"]),"lower",int((q["map"]<q.side).sum()),"| fix-map "+ci(q.fix-q["map"])+" lower %d"%(q["map"]<q.fix).sum() if "fix" in q else ""); return q
def paired(d,lab):   # same maps on both sides of the contrast
    s=d[d.what=="side"].set_index(["type","where","fix"]).sh; o=[]
    for r in d[d.what=="map"].itertuples():
        a,b=r.where.split("/")
        if (r.type,a,r.fix) in s.index and (r.type,b,r.fix) in s.index: o.append((r.type,r.where,(s[r.type,a,r.fix]+s[r.type,b,r.fix])/2,r.sh))
    o=pd.DataFrame(o,columns="type where side map".split()); q=o.groupby("type")[["side","map"]].mean(); print(lab,"paired same maps n",len(q),"side",ci(q.side),"map",ci(q["map"]),"diff",ci(q.side-q["map"])); print("    ",o.groupby("where")[["side","map"]].agg(["size","mean"]).round(2).to_string().replace("\n","\n     "))
SM=sorted({k.split("|")[1] for b,k in D if k.endswith("|removed")}); TT=sorted({k.split("|")[1] for b,k in D if k.endswith("|taste")}); F=("removed","flipped","match")
if __name__=="__main__":
    T=pd.read_csv("results/matched_types_conservative.csv").set_index("cell_type").loc[names]
    print("base types",base.sum())
    for K in(20,10):
        for p in("main","1.0"): d=table(p,F,SM,K); summ(d,f"SMELL {p} top{K}"); paired(d,f"SMELL {p} top{K}"); summ(table(p,F,SM,K,half=True),"   map with single sides")
    for p in("1.0","1.4"):
        for K in(10,20): d=table(p,("taste",),TT,K); q=summ(d,f"TASTE {p} top{K}"); paired(d,"  "); PIL={'BM_InOm','ENS1','LB1a','LB2a','PhG1c','PhG8','TPMN2','aPhM1','claw_tpGRN','dorsal_tpGRN'}; x=q[~q.index.isin(PIL)]; y=q[q.index.isin(PIL)]; print("   new",len(x),ci(x.side-x["map"]),"old",len(y),ci(y.side-y["map"])); summ(table(p,("taste",),TT,K,half=True),"   single sides")
