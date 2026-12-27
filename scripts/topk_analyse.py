"""Pre-specified analysis, results/fix-topk/design.md. usage: topk_analyse.py selftest | main | common"""
import sys; sys.path.insert(0,"scripts")
from topk_lib import *
import itertools
rng=np.random.default_rng(12345); SPL=50
def top(x,K): o=np.lexsort((rng.random(len(x)),-x)); return o[:K]
def overlap(A,B,K):
    """A,B: trials x cells. within A, within B, between; averaged over random half splits"""
    n=len(A)//2; w=np.zeros((SPL,3))
    for s in range(SPL):
        p,q=rng.permutation(len(A)),rng.permutation(len(B)); T=[top(X[i].sum(0),K) for X,i in ((A,p[:n]),(A,p[n:]),(B,q[:n]),(B,q[n:]))]
        h=lambda i,j:len(np.intersect1d(T[i],T[j]))/K; w[s]=h(0,1),h(2,3),(h(0,2)+h(0,3)+h(1,2)+h(1,3))/4
    return w.mean(0)
def ci(x): x=np.asarray(x,float); r=np.random.default_rng(1); z=x[r.integers(0,len(x),(10000,len(x)))].mean(1); return x.mean(),*np.percentile(z,[2.5,97.5])
if sys.argv[1]=="selftest":
    lam=np.concatenate([np.linspace(60,20,40),np.full(400,6.)]); d=lam.copy(); d[:10],d[30:40]=lam[30:40],lam[:10]
    for n,l2 in (("same rates",lam),("same rates x2",lam*2),("10 leaders replaced",d)):
        v=np.array([overlap(rng.poisson(lam,(10,440)),rng.poisson(l2,(10,440)),20) for _ in range(20)]).mean(0); print(n,"within",v[:2].round(2),"between",v[2].round(2),"excess",round(v[:2].mean()-v[2],2))
    sys.exit()
part=sys.argv[1]; OUT="results/fix-topk/"; SRC=dict(fafb="net783",banc="banc",male="male"); rows=[]; tl=[]; fail=[]; types=sorted(pd.read_csv("results/matched_types_conservative.csv").cell_type); tix={t:i for i,t in enumerate(types)}; TR={}
for b in DS:
    m=Map(b); ch=json.load(open(OUT+f"choice_{b}.json")); g=ch["gain"] if part=="main" else 1.0; FX={"removed":"removed","flipped":"flipped","tire_std":"tire_0.5_500","tire_match":ch["dose"]}
    x=open(f"data/derived/{SRC[b]}.bin","rb"); N,M=np.fromfile(x,np.int64,2); ptr=np.fromfile(x,np.int64,N+1); post=np.fromfile(x,np.int32,M); wt=np.abs(np.fromfile(x,np.float32,M)); x.close()
    if b=="fafb": q=pd.read_csv("external/Drosophila_brain_model/Completeness_783.csv",index_col=0).index; s=pd.read_feather("data/raw/fafb_783/meta.feather").assign(i=lambda d:d.fafb_783_id.astype("int64")).drop_duplicates("i").set_index("i").reindex(q).super_class
    else: s=pd.read_feather(f"data/derived/{b}_nodes.feather")["super_class" if b=="banc" else "superclass"]
    outn=s.fillna("").str.contains("descending|motor").to_numpy(); code=m.n.type.map(tix).fillna(-1).astype(int).to_numpy(); sz=np.bincount(code[code>=0],minlength=len(types))
    for t in NEW:
        st=np.concatenate(m.stim(t)[0]); base=~m.al.copy(); base[st]=False; sy=np.zeros(N)
        for i in st: sy[post[ptr[i]:ptr[i+1]]]+=wt[ptr[i]:ptr[i+1]]
        R={}
        for f,k in dict(none="none",**FX).items():
            z=np.load(f"{D}runs/{b}__{g}__{t}__{k}.npz"); A=np.zeros((len(z["C"]),N),np.float32); A[:,z["i"]]=z["C"]/float(z["dur"]); A[:,~base]=0; R[f]=A; fail.append(dict(map=b,gain=g,type=t,fix=f,active=int((A.mean(0)>=5).sum()),total=A.sum(1).mean(),worst=A.sum(1).max(),runaway=bool(A.sum(1).max()>1e5)))
            if f!="none": v=np.bincount(code[code>=0],A.mean(0)[code>=0],len(types))/np.maximum(sz,1); TR[b,t,f]=v
        for f1,f2 in itertools.combinations(FX,2):
            A,B=R[f1],R[f2]; a,c=A.mean(0)>=5,B.mean(0)>=5; both=int(min(a.sum(),c.sum())); r=dict(map=b,gain=g,type=t,pair=f1+"|"+f2,nA=int(a.sum()),nB=int(c.sum()),contained=(a&c).sum()/max(both,1),jaccard=(a&c).sum()/max((a|c).sum(),1),spike_ratio=B.sum()/max(A.sum(),1),runaway=bool(max(A.sum(1).max(),B.sum(1).max())>1e5))
            for name,mask in (("all",base),("indirect",base&(sy<5)),("output",base&outn)):
                n5=int(min((a&mask).sum(),(c&mask).sum())); r["n5_"+name]=n5; i=np.flatnonzero(mask&(A.any(0)|B.any(0)))
                for K in ((10,20,50) if name=="all" else (20,) if name=="indirect" else (10,)):
                    if n5>=K: r[f"wA_{name}{K}"],r[f"wB_{name}{K}"],r[f"bt_{name}{K}"]=overlap(A[:,i],B[:,i],K)
            r["ok"]=r["n5_all"]>=20 and not r["runaway"]; rows.append(r)
    print(b,"done",flush=True)
r=pd.DataFrame(rows); fl=pd.DataFrame(fail); r.to_csv(OUT+f"pairs_{part}.csv",index=False); fl.to_csv(OUT+f"runs_{part}.csv",index=False); np.savez_compressed(OUT+f"typerates_{part}.npz",keys=["|".join(k) for k in TR],V=np.array(list(TR.values()),np.float32),types=types)
for K in ("all10","all20","all50","indirect20","output10"): r["ex_"+K]=(r["wA_"+K]+r["wB_"+K])/2-r["bt_"+K] if "bt_"+K in r else np.nan
print("\nRUNS PER FIX: inputs with runaway / median active cells"); print(fl.groupby(["fix","map"]).agg(run=("runaway","sum"),active=("active","median")).unstack().to_string())
P=r[r.pair=="removed|tire_match"]; ok=P.pivot(index="type",columns="map",values="ok")[DS]; S=ok.index[ok.all(axis=1)]; print("\nCOUNTABLE inputs per map",ok.sum().to_dict(),"| in all three:",len(S),list(S))
print("\nPRIMARY removed vs matched tiring, top 20")
for b in DS:
    p=P[(P["map"]==b)&P.type.isin(S)] if len(S)>=5 else P[(P["map"]==b)&P.ok]
    if len(p)<3: print(b,"too few"); continue
    print(b,"n",len(p),"within %.2f %.2f between %.2f"%tuple(p[["wA_all20","wB_all20","bt_all20"]].mean()),"excess %.3f [%.3f, %.3f]"%ci(p.ex_all20),"| spike ratio within 1.5x: %.0f%%"%(100*p.spike_ratio.between(1/1.5,1.5).mean()),"median ratio %.2f"%p.spike_ratio.median())
print("\nALL PAIRS, all countable inputs in each map: mean excess (n)"); q=r[~r.runaway]; T=[]
for (pr,b),p in q.groupby(["pair","map"]):
    e=dict(pair=pr,map=b,contained=p.contained.median(),jaccard=p.jaccard.median(),ratio=p.spike_ratio.median())
    for K in ("all10","all20","all50","indirect20","output10"):
        v=p["ex_"+K].dropna(); e[K]="%.2f [%.2f,%.2f] n%d"%(*ci(v),len(v)) if len(v)>2 else f"n{len(v)}"
    T.append(e)
T=pd.DataFrame(T); T.to_csv(OUT+f"summary_{part}.csv",index=False); print(T.round(2).to_string())
o=[]; bad={(x.map,x.type,x.fix) for x in fl.itertuples() if x.runaway}
def sh(k1,k2,K=20):
    if k1 in bad or k2 in bad: return
    u,v=TR[k1].copy(),TR[k2].copy(); u[tix[k1[1]]]=v[tix[k1[1]]]=0
    return len(np.intersect1d(top(u,K),top(v,K)))/K if min((u>=5).sum(),(v>=5).sum())>=K else None
F=["removed","flipped","tire_std","tire_match"]
for t in NEW:
    o+=[("other fix, same map",sh((b,t,f),(b,t,h))) for b in DS for f,h in itertools.combinations(F,2)]+[("other map, same fix",sh((b,t,f),(c,t,f))) for b,c in itertools.combinations(DS,2) for f in F]
o=pd.DataFrame(o,columns=["what","top20_types_shared"]).dropna(); print("\nCELL-TYPE LEVEL"); print(o.groupby("what").top20_types_shared.agg(["size","mean","median"]).round(2).to_string())
