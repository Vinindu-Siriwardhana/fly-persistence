"""usage: map_test.py run MAP GAIN THREADS | report GAIN"""
import sys; sys.path.insert(0,"scripts")
import topk_lib as L; from topk_lib import *
A={s["type"]:s for s in json.load(open(O+"stimuli.json")) if s["ok"] and s["sense"] in("gustatory","tactile")}; L.ST.update(A); INP=sorted(A); PIL={t for t in A if A[t]["arm"]=="main"}; R="data/derived/topk/taste/"; os.makedirs(R,exist_ok=True)
if sys.argv[1]=="run":
    b,g,th=sys.argv[2],float(sys.argv[3]),int(sys.argv[4]); m=Map(b)
    for t in INP:
        o=f"{R}{b}__{g}__{t}.npz"
        if os.path.exists(o): continue
        C=m.run(t,"none",10,10500,th,"maptest",g); i=np.flatnonzero(C.any(0)); np.savez_compressed(o+".part.npz",i=i.astype(np.int32),C=C[:,i]); os.replace(o+".part.npz",o)
    print(b,g,"done",flush=True); sys.exit()
g0=float(sys.argv[2]); types=sorted(pd.read_csv("results/matched_types_conservative.csv").cell_type); tix={t:i for i,t in enumerate(types)}; rng=np.random.default_rng(3); H={}; drop=set(); bad=[]
for b in DS:
    m=Map(b); code=m.n.type.map(tix).fillna(-1).astype(int).to_numpy(); drop|=set(code[m.al&(code>=0)]); S=[(m.n.side==s).to_numpy()&(code>=0) for s in ("left","right")]
    for t in INP:
        st=np.zeros(m.N,bool); st[np.concatenate(m.stim(t)[0])]=True; z=np.load(f"{R}{b}__{g0}__{t}.npz"); i,C=z["i"],z["C"].astype(float); ok=~st[i]&~m.al[i]
        if C[:,ok].sum(1).max()>1e5: bad.append(b+"/"+t); continue
        def rate(tr,msk): q=msk[i]&ok; return np.bincount(code[i][q],C[tr][:,q].mean(0),len(types))/np.maximum(np.bincount(code[msk],minlength=len(types)),1)
        p=np.arange(10); H[b,t]=[rate(p,S[0]|S[1]),rate(p[:5],S[0]|S[1]),rate(p[5:],S[0]|S[1]),rate(p,S[0]),rate(p,S[1])]
keep=np.ones(len(types)); keep[list(drop)]=0; print("gain",g0,"runaway:",bad)
for K in (10,20):
    def sh(u,v,t):
        k=keep.copy(); k[tix[t]]=0; u,v=u*k,v*k
        if min((u>=5).sum(),(v>=5).sum())<K: return np.nan
        top=lambda x:np.lexsort((rng.random(len(x)),-x))[:K]; return np.mean([len(np.intersect1d(top(u),top(v)))/K for _ in range(10)])
    W=[]
    for t in INP:
        for b in DS:
            if (b,t) in H: h=H[b,t]; W+=[(t,"repeat",b,sh(h[1],h[2],t)),(t,"other side",b,sh(h[3],h[4],t))]
        for b,c in ((0,1),(0,2),(1,2)):
            if (DS[b],t) in H and (DS[c],t) in H: W.append((t,"other map",DS[b]+"/"+DS[c],sh(H[DS[b],t][0],H[DS[c],t][0],t)))
    r=pd.DataFrame(W,columns=["type","what","where","shared"]).dropna(); r.to_csv(f"results/map-test/shared_{g0}_top{K}.csv",index=False); q=r.groupby(["type","what"]).shared.mean().unstack().reindex(columns=["repeat","other side","other map"]).dropna(); print(f"\nTOP {K}: inputs {len(q)}",list(q.index))
    def ci(x): x=np.asarray(x); z=x[np.random.default_rng(1).integers(0,len(x),(10000,len(x)))].mean(1); return "%.2f [%.2f, %.2f]"%(x.mean(),*np.percentile(z,[2.5,97.5]))
    if len(q)>1:
        for w in q: print("  %-11s"%w,ci(q[w]))
        d=q["other side"]-q["other map"]; print("  side - map ",ci(d),"| map lower in",int((d>0).sum()),"of",len(d)); n=d[~d.index.isin(PIL)]; print("  new inputs only:",len(n),ci(n) if len(n)>1 else ""); print(r.groupby(["what","where"]).shared.agg(["size","mean"]).round(2).to_string())
