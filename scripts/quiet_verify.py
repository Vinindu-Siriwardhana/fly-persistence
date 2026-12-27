"""Separately written check of v2_quiet.py: pandas labels, all equal splits by fixed rule, several quiet limits."""
import numpy as np,pandas as pd,glob,re
n=pd.read_feather("data/derived/pilot/male_nodes.feather"); V="data/derived/topk/v2/quiet_male_"
T=sorted(re.search(r"quiet_male_(.+)_removed",f)[1] for f in glob.glob(V+"*_removed.npz")); lates=[]
def load(t,f):
    z=np.load(f"{V}{t}_{f}.npz"); d=pd.DataFrame(z["C"].T.astype(float),index=z["i"]); k=(n.type!=t)&~n.alln; return d[k.to_numpy()[d.index]],z["late"]
def top(d,c): return set(d[c].mean(axis=1).sort_index().sort_values(ascending=False,kind="stable").index[:20])
def excess(A,B,a,b,rng):
    h=min(len(a),len(b))//2; e=[]
    for _ in range(60):
        p,q=rng.permutation(a),rng.permutation(b); w,x,y,z=top(A,p[:h]),top(A,p[h:2*h]),top(B,q[:h]),top(B,q[h:2*h]); e.append((len(w&x)+len(y&z))/40-(len(w&y)+len(w&z)+len(x&y)+len(x&z))/80)
    return np.mean(e)
D={t:(load(t,"removed"),load(t,"tire_0.5_500")) for t in T}; L=np.concatenate([x[1] for v in D.values() for x in v]); print("inputs",len(T),"trials",len(L)); print("late activity histogram",np.histogram(L,[0,1,500,1000,2000,5000,10000,30000,50000,80000,2e5]))
for lim in (500,2000,10000):
    r=[]
    for t in T:
        (A,la),(B,lb)=D[t]; a,b=np.flatnonzero(la<=lim),np.flatnonzero(lb<=lim); m=min(len(a),len(b))
        if m<4 or min((A[a].mean(axis=1)>=5).sum(),(B[b].mean(axis=1)>=5).sum())<20: continue
        rng=np.random.default_rng(3); k=np.arange(10); allp=[excess(A,B,rng.permutation(k)[:m],rng.permutation(k)[:m],rng) for _ in range(6)]; r.append((t,np.mean(allp),excess(A,B,a,b,rng)))
    r=pd.DataFrame(r,columns=["t","all","quiet"]); print("limit",lim,"inputs",len(r),"all %.3f quiet %.3f"%(r["all"].mean(),r.quiet.mean()),"without VM1 quiet %.3f"%r[r.t!="ORN_VM1"].quiet.mean())
