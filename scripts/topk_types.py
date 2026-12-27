"""Post hoc: cell-type top-20 agreement for repeat / other fix / other side of same brain / other map. usage: topk_types.py main|common
Same inputs, same 20-type lists, strictly matched types, stimulated type and all ALLN types excluded."""
import sys; sys.path.insert(0,"scripts")
from topk_lib import *
import itertools
part=sys.argv[1]; types=sorted(pd.read_csv("results/matched_types_conservative.csv").cell_type); tix={t:i for i,t in enumerate(types)}; K=20; rng=np.random.default_rng(3); H={}; bad=set(); drop=set()
F={"removed":0,"flipped":0,"tire_match":0}
for b in DS:
    m=Map(b); ch=json.load(open(f"results/fix-topk/choice_{b}.json")); g=ch["gain"] if part=="main" else 1.0; code=m.n.type.map(tix).fillna(-1).astype(int).to_numpy(); drop|=set(code[m.al&(code>=0)]); L,R=[(m.n.side==s).to_numpy()&(code>=0) for s in ("left","right")]
    for t in NEW:
        st=np.zeros(m.N,bool); st[np.concatenate(m.stim(t)[0])]=True
        for f in F:
            z=np.load(f"{D}runs/{b}__{g}__{t}__{ch['dose'] if f=='tire_match' else f}.npz"); i,C=z["i"],z["C"].astype(float); ok=~st[i]&~m.al[i]
            if C[:,ok].sum(1).max()>1e5: bad.add((b,t,f)); continue
            def rate(tr,msk): q=msk[i]&ok; return np.bincount(code[i][q],C[tr][:,q].mean(0),len(types))/np.maximum(np.bincount(code[msk],minlength=len(types)),1)
            p=rng.permutation(10); H[b,t,f]=dict(all=rate(p,L|R),h1=rate(p[:5],L|R),h2=rate(p[5:],L|R),L=rate(p,L),R=rate(p,R))
keep=np.ones(len(types)); keep[list(drop)]=0
def sh(u,v,t):
    k=keep.copy(); k[tix[t]]=0; u,v=u*k,v*k
    if min((u>=5).sum(),(v>=5).sum())<K: return np.nan
    top=lambda x:np.lexsort((rng.random(len(x)),-x))[:K]; return np.mean([len(np.intersect1d(top(u),top(v)))/K for _ in range(10)])
rows=[]
for t in NEW:
    for b in DS:
        for f in F:
            if (b,t,f) in H: h=H[b,t,f]; rows+=[(t,"repeat",b,sh(h["h1"],h["h2"],t)),(t,"other side, same brain",b,sh(h["L"],h["R"],t))]
        for f1,f2 in itertools.combinations(F,2):
            if (b,t,f1) in H and (b,t,f2) in H: rows.append((t,"other fix, same brain",b+" "+f1+"/"+f2,sh(H[b,t,f1]["all"],H[b,t,f2]["all"],t)))
    for b,c in itertools.combinations(DS,2):
        for f in F:
            if (b,t,f) in H and (c,t,f) in H: rows.append((t,"other map, same fix",b+"/"+c,sh(H[b,t,f]["all"],H[c,t,f]["all"],t)))
r=pd.DataFrame(rows,columns=["type","what","where","shared"]).dropna(); r.to_csv(f"results/fix-topk/types_{part}.csv",index=False); p=r.groupby(["type","what"]).shared.mean().unstack(); q=p.dropna(); print("inputs with every comparison:",len(q)); g=np.random.default_rng(1)
for w in ["repeat","other fix, same brain","other side, same brain","other map, same fix"]: x=q[w].to_numpy(); z=x[g.integers(0,len(x),(10000,len(x)))].mean(1); print("%-24s %.2f [%.2f, %.2f]"%(w,x.mean(),*np.percentile(z,[2.5,97.5])))
print("inputs where other map < other side:",int((q["other map, same fix"]<q["other side, same brain"]).sum()),"of",len(q)); print(r[r.what!="other fix, same brain"].groupby(["what","where"]).shared.agg(["size","mean"]).round(2).to_string())
