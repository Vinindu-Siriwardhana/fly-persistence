"""Analysis of the corrected rerun. usage: v2_analyse.py A|B   A = main code path; B = second implementation (deterministic ties, odd/even halves)"""
import sys,json,itertools,numpy as np,pandas as pd
IMP=sys.argv[1]; V="data/derived/topk/v2/"; OUT="results/fix-topk-v2/"; DS=["fafb","banc","male"]; LIM=2000; rng=np.random.default_rng(77); S=json.load(open("data/derived/pilot/stimuli.json")); SEEN={"ORN_D","ORN_DC1","ORN_DL2d","ORN_DM1","ORN_DM5","ORN_VC1","ORN_VM2","ORN_VM7d","ORN_DA4m"}
NEW=[s["type"] for s in S if s["ok"] and s["sense"]=="olfactory" and s["type"] not in SEEN]; TT=[s["type"] for s in S if s["ok"] and s["sense"] in("gustatory","tactile")]; PIL={s["type"] for s in S if s["arm"]=="main"}
CH={b:json.load(open(OUT+f"choice_{b}.json")) for b in DS}; ND={b:pd.read_feather(f"data/derived/pilot/{b}_nodes.feather") for b in DS}; types=sorted(pd.read_csv("results/matched_types_conservative.csv").cell_type); ix={t:i for i,t in enumerate(types)}
CODE={b:ND[b].type.map(ix).fillna(-1).astype(int).to_numpy() for b in DS}; loc=set().union(*[set(CODE[b][ND[b].alln&(CODE[b]>=0)]) for b in DS])
def top(x,K,det=False): return set((np.lexsort((np.arange(len(x)),-x)) if IMP=="B" else np.lexsort((rng.random(len(x)),-x)))[:K])
def load(b,g,t,f):
    z=np.load(f"{V}{b}__{g}__{t}__{f}.npz"); i=z["i"]; n=ND[b]; ok=((n.type!=t)&~n.alln).to_numpy()[i]; return i[ok],z["C"][:,ok].astype(np.float32),int(z["late"].max())
def ci(x): x=np.asarray(x,float); q=x[np.random.default_rng(1).integers(0,len(x),(10000,len(x)))].mean(1); return "%.3f [%.3f, %.3f]"%(x.mean(),*np.percentile(q,[2.5,97.5])) if len(x)>1 else str(x)
def cells(A,B,K):
    (ia,a),(ib,b)=A,B; u=np.union1d(ia,ib); X=np.zeros((10,len(u)),np.float32); Y=X.copy(); X[:,np.searchsorted(u,ia)]=a; Y[:,np.searchsorted(u,ib)]=b; w=[]
    for s in range(1 if IMP=="B" else 50):
        p,q=(np.r_[0:10:2,1:10:2],)*2 if IMP=="B" else (rng.permutation(10),rng.permutation(10)); T=[top(Z.sum(0),K) for Z in (X[p[:5]],X[p[5:]],Y[q[:5]],Y[q[5:]])]; h=lambda i,j:len(T[i]&T[j])/K; w.append((h(0,1),h(2,3),(h(0,2)+h(0,3)+h(1,2)+h(1,3))/4))
    return np.mean(w,0)
FX={b:dict(removed="removed",flipped="flipped",tire_std="tire_0.5_500",tire_match=CH[b]["dose"]) for b in DS}; print({b:CH[b] for b in DS})
def rates(b,t,i,C,tr=slice(None)):
    c=CODE[b]; o=[]; L,R=[(ND[b].side==s).to_numpy()&(c>=0) for s in ("left","right")]
    for k in (L|R,L,R): q=k[i]; o.append(np.bincount(c[i[q]],C[tr][:,q].mean(0),len(types))/np.maximum(np.bincount(c[k],minlength=len(types)),1))
    for v in o: v[list(loc)+[ix[t]]]=0
    return o
def share(u,v,K): return len(top(u,K)&top(v,K))/K if min((u>=5).sum(),(v>=5).sum())>=K else np.nan
rows=[]; run=[]; H={}
for b in DS:
    for t in NEW:
        D={f:load(b,CH[b]["gain"],t,k) for f,k in FX[b].items()}
        for f,(i,C,l) in D.items(): run.append((b,t,f,l,C.sum(1).mean(),(C.mean(0)>=5).sum())); H[b,t,f]=None if l>LIM else rates(b,t,i,C)+[rates(b,t,i,C,slice(0,5))[0],rates(b,t,i,C,slice(5,10))[0]]
        for f,g in itertools.combinations(FX[b],2):
            if f=="tire_std" and FX[b]["tire_std"]==FX[b]["tire_match"]: continue
            A,B=D[f],D[g]; n5=min((A[1].mean(0)>=5).sum(),(B[1].mean(0)>=5).sum()); live=max(A[2],B[2])<=LIM; r=dict(map=b,type=t,pair=f+"|"+g,n5=n5,live=live,ok=n5>=20 and live,ratio=B[1].sum()/max(A[1].sum(),1))
            for K in (10,20):
                if live and n5>=K: r[f"wA{K}"],r[f"wB{K}"],r[f"bt{K}"]=cells(A[:2],B[:2],K); r[f"ex{K}"]=(r[f"wA{K}"]+r[f"wB{K}"])/2-r[f"bt{K}"]
            rows.append(r)
r=pd.DataFrame(rows); q=pd.DataFrame(run,columns="map type fix late total active".split()); r.to_csv(OUT+f"pairs_{IMP}.csv",index=False); q.to_csv(OUT+"runs.csv",index=False)
print("\nINPUTS IN RUNAWAY of 28 / median active cells\n",q.groupby(["fix","map"]).agg(run=("late",lambda s:(s>LIM).sum()),active=("active","median"),maxtotal=("total","max")).unstack().round(0).to_string())
P=r[r.pair=="removed|tire_match"]; ok=P.pivot(index="type",columns="map",values="ok"); C3=ok.index[ok.all(axis=1)]; print("\nPRIMARY countable",ok.sum().to_dict(),"all three",len(C3))
for (pr,b),p in r.groupby(["pair","map"],sort=False):
    s=p[p.ok]; c=p[p.type.isin(C3)&p.ok]
    if len(s)>1: print(pr,b,"| all countable n",len(s),"excess",ci(s.ex20),"max %.2f"%s.ex20.max(),"| common n",len(c),ci(c.ex20) if len(c)>1 else "","within %.2f/%.2f between %.2f"%tuple(c[["wA20","wB20","bt20"]].mean()) if len(c) else "","| ratio med %.2f in1.5x %.0f%%"%(c.ratio.median(),100*c.ratio.between(1/1.5,1.5).mean()) if len(c) else "","| top10 n",p.ex10.notna().sum(),ci(p.ex10.dropna()) if p.ex10.notna().sum()>1 else "")
F3=["removed","flipped","tire_match"]
def maps(inputs,get,fixes,Ks,label):
    for K in Ks:
        W=[]
        for t in inputs:
            for f in fixes:
                h={b:get(b,t,f) for b in DS}
                for b,c in itertools.combinations(DS,2):
                    if h[b] is None or h[c] is None: continue
                    m=share(h[b][0],h[c][0],K); s=[share(h[x][1],h[x][2],K) for x in (b,c)]; p=[share(h[x][3],h[x][4],K) for x in (b,c)]
                    of=[share(h[x][0],get(x,t,f2)[0],K) for x in (b,c) for f2 in fixes if f2!=f and get(x,t,f2) is not None]
                    if not np.isnan([m]+s+p).any() and not (of and np.isnan(of).any()): W.append((t,b+"/"+c,np.mean(p),np.mean(of) if of else np.nan,np.mean(s),m))
        d=pd.DataFrame(W,columns=["type","maps","repeat","fix","side","map"]); d.to_csv(OUT+f"maps_{label}_top{K}_{IMP}.csv",index=False)
        if not len(d): print("\n",label,K,"no inputs"); continue
        g=d.groupby("type")[["repeat","fix","side","map"]].mean(); print(f"\nMAPS {label} top {K}, paired, inputs {len(g)}"); [print("  ",c,ci(g[c])) for c in g if g[c].notna().all()]; x=g.side-g["map"]; print("   side - map",ci(x),"map lower",int((x>0).sum()),"of",len(x)); n=x[~x.index.isin(PIL)]; print("   not in pilot",len(n),ci(n)) if label=="taste" and len(n)>1 else None
        if g.fix.notna().all(): y=g.fix-g["map"]; print("   fix - map",ci(y),"map lower",int((y>0).sum()),"of",len(y))
        print("  ",d.groupby("maps")["map"].agg(["size","mean"]).round(2).T.to_dict())
maps(NEW,lambda b,t,f:H[b,t,f],F3,(20,10),"smell")
G={}; bad=[]
for b in DS:
    for t in TT: i,C,l=load(b,1.0,t,"none"); bad+=[b+"/"+t] if l>LIM else []; G[b,t]=None if l>LIM else rates(b,t,i,C)+[rates(b,t,i,C,slice(0,5))[0],rates(b,t,i,C,slice(5,10))[0]]
print("\ntaste/touch runaway",bad); maps(TT,lambda b,t,f:G[b,t],["none"],(10,20),"taste")
