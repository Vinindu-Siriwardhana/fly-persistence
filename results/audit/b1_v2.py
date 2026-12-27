"""Own recomputation of the v2 rerun. No import of project analysis code."""
import numpy as np,pandas as pd,json,itertools,glob,os
g=np.random.default_rng(2024); B=("fafb","banc","male"); V="data/derived/topk/v2/"; M=np.load("results/audit/tr_meta.npz"); names=M["names"]; ix={t:i for i,t in enumerate(names)}; base=~np.isin(names,M["loc"]); nT=len(names)
CH={b:json.load(open(f"results/fix-topk-v2/choice_{b}.json")) for b in B}; S=json.load(open("data/derived/pilot/stimuli.json")); PIL={s["type"] for s in S if s["arm"]=="main"}
P=[os.path.basename(f)[:-4].split("__") for f in glob.glob(V+"*.npz")]; SM=sorted({p[2] for p in P if p[2].startswith("ORN")}); TT=sorted({p[2] for p in P if not p[2].startswith("ORN")}); print(len(P),len(SM),len(TT))
def ci(x): x=np.asarray(x,float); x=x[~np.isnan(x)]; return "n%d "%len(x)+("%.3f [%.3f,%.3f]"%(x.mean(),*np.percentile(x[g.integers(0,len(x),(10000,len(x)))].mean(1),[2.5,97.5])) if len(x)>1 else str(x))
def topk(v,k): return np.argsort(-(v+g.random(len(v))*1e-7))[:k]
PERM=[(g.permutation(10),g.permutation(10)) for _ in range(30)]; cells=[];late={};tot={};TR={}
for b in B:
    n=pd.read_feather(f"data/derived/pilot/{b}_nodes.feather"); al=n.alln.to_numpy(); ty=n.type.to_numpy(object); sd=n.side.map({"left":0,"right":1}).fillna(-1).astype(int).to_numpy(); c=n.type.map(ix).fillna(-1).astype(int).to_numpy(); good=(c>=0)&(sd>=0); cn=M[b].astype(float); N=len(n)
    def load(gn,t,k):
        z=np.load(f"{V}{b}__{gn}__{t}__{k}.npz"); i,C=z["i"],z["C"]; ok=~al[i]&~((ty[i]==t)&(sd[i]>=0)); i,C=i[ok],C[:,ok]; q=good[i]; r=np.array([np.bincount(c[i[q]]*2+sd[i[q]],x[q],2*nT) for x in C]).reshape(10,nT,2); r[:,ix[t]]=0; r[:,~base]=0
        f=lambda tr:r[tr].mean(0).sum(1)/np.maximum(cn.sum(1),1); a=np.arange(10); m=r.mean(0)/np.maximum(cn,1); return i,C.astype(float),z["late"],[f(a),m[:,0],m[:,1],f(a[:5]),f(a[5:])]
    for t in SM:
        D={}
        for f,k in(("removed","removed"),("flipped","flipped"),("std","tire_0.5_500"),("match",CH[b]["dose"])):
            i,C,l,r=load(CH[b]["gain"],t,k); D[f]=(i,C); late[b,t,f]=l; tot[b,t,f]=C.sum(1); TR[b,t,f]=r
        for x,y in(("removed","match"),("removed","flipped"),("removed","std")):
            (i,X),(j,Y)=D[x],D[y]; n5=min((X.mean(0)>=5).sum(),(Y.mean(0)>=5).sum())
            if n5<20: cells.append((b,t,x+"|"+y,n5,np.nan,Y.sum()/X.sum())); continue
            u=np.union1d(i,j); XX=np.zeros((10,len(u))); YY=XX.copy(); XX[:,np.searchsorted(u,i)]=X; YY[:,np.searchsorted(u,j)]=Y; e=[]
            for p,q in PERM:
                a1,a2,b1,b2=[set(topk(Z.sum(0),20)) for Z in(XX[p[:5]],XX[p[5:]],YY[q[:5]],YY[q[5:]])]; e.append((len(a1&a2)+len(b1&b2))/40-np.mean([len(a&d) for a in(a1,a2) for d in(b1,b2)])/20)
            cells.append((b,t,x+"|"+y,n5,np.mean(e),Y.sum()/X.sum()))
    for t in TT: i,C,l,r=load(1.0,t,"none"); late[b,t,"none"]=l; tot[b,t,"none"]=C.sum(1); TR[b,t,"none"]=r
d=pd.DataFrame(cells,columns="map type pair n5 ex ratio".split())
def sh(u,v,k): return np.nan if min((u>=5).sum(),(v>=5).sum())<k else np.mean([len(np.intersect1d(topk(u,k),topk(v,k)))/k for _ in range(5)])
def maps(inp,F,k,LIM):
    W=[]
    for t in inp:
        for f in F:
            for a,b in itertools.combinations(B,2):
                if max(late[a,t,f].max(),late[b,t,f].max())>LIM: continue
                m=sh(TR[a,t,f][0],TR[b,t,f][0],k); s=np.mean([sh(TR[x,t,f][1],TR[x,t,f][2],k) for x in(a,b)]); r=np.mean([sh(TR[x,t,f][3],TR[x,t,f][4],k) for x in(a,b)]); fx=[sh(TR[x,t,f][0],TR[x,t,h][0],k) for x in(a,b) for h in F if h!=f and late[x,t,h].max()<=LIM]
                if not np.isnan([m,s,r]+fx).any(): W.append((t,a+"/"+b,r,np.mean(fx) if fx else np.nan,s,m))
    w=pd.DataFrame(W,columns="type maps repeat fix side map".split()); q=w.groupby("type")[["repeat","fix","side","map"]].mean(); x=q.side-q["map"]; print("   maps top",k,"LIM",LIM,{c:ci(q[c])[3:] for c in q if q[c].notna().all()},"diff",ci(x),"lower",int((x>0).sum()),"| new",ci(x[~x.index.isin(PIL)]) if len(F)==1 else ""); return q
for LIM in(1000,1e9):
    print("\nLIM",LIM); d["live"]=[max(late[m,t,p.split("|")[0]].max(),late[m,t,p.split("|")[1]].max())<=LIM for m,t,p in zip(d["map"],d.type,d.pair)]
    print("  runaway inputs",{(b,f):sum(late[b,t,f].max()>LIM for t in SM) for b in B for f in("removed","flipped","match","std")})
    for p in d.pair.unique():
        q=d[(d.pair==p)&d.live&(d.n5>=20)]; c=q.groupby("type").size(); S3=c.index[c==3]; print("  ",p,"common",len(S3),{b:ci(q[q["map"]==b].ex)+" max %.2f"%q[q["map"]==b].ex.max() for b in B},"common:",{b:ci(q[(q["map"]==b)&q.type.isin(S3)].ex)[3:] for b in B} if p=="removed|match" and len(S3)>1 else "")
    maps(SM,("removed","flipped","match"),10,LIM); maps(TT,("none",),10,LIM)
q=maps(TT,("none",),10,2000); print(q.assign(pil=q.index.isin(PIL)).round(2).to_string())
q=d[(d.pair=="removed|match")]; print("why excluded",{b:(int((q[q["map"]==b].n5<20).sum()),int((~q[q["map"]==b].live).sum())) for b in B})
print("ENS1 responders",{b:int((TR[b,"ENS1","none"][0]>=5).sum()) for b in B})
print("\nlate>0 runs"); 
for k,l in late.items():
    if l.max()>0 or tot[k].max()>4*max(tot[k].min(),500): print(k,"late",np.sort(l).tolist(),"tot",np.sort(tot[k]).astype(int).tolist())
for b in B:
    c=pd.read_csv(f"results/fix-topk-v2/common_{b}.csv"); print(b,"common",len(c),{L:c[c.late>L].groupby("fix").size().to_dict() for L in(0,500,2000,10000)}, "late 1-5000:",c[(c.late>0)&(c.late<5000)][["type","fix","total","late"]].values.tolist())
    c=pd.read_csv(f"results/fix-topk-v2/calibration_{b}.csv"); print(c[c.late>0].to_string())
    print(c[c.gain==CH[b]["gain"]].pivot(index="type",columns="fix",values="total").median().round(0).to_dict())
