"""Male gain 1.4, quiet-trial test. usage: v2_quiet.py run PART(0-2) | report"""
import sys; ARG=sys.argv[1:]; sys.argv=["v2.py","none","male"]; exec(open("scripts/v2.py").read().split('if part=="cal":')[0])
fn=lambda t,f:f"{V}quiet_male_{t}_{f}.npz"; FF=("removed","tire_0.5_500")
if ARG[0]=="run":
    for t,f in [(t,f) for t in NEW for f in FF][int(ARG[1])::3]:
        if os.path.exists(fn(t,f)): continue
        C,l,s=sim(t,f,1.4,10,"quiet"); i=np.flatnonzero(C.any(0)); np.savez_compressed(fn(t,f),i=i,C=C[:,i],late=l,total=s)
else:
    rng=np.random.default_rng(5); rows=[]
    for t in NEW:
        Z=[np.load(fn(t,f)) for f in FF]; u=np.union1d(Z[0]["i"],Z[1]["i"]); G,_=m.stim(t); keep=~m.al[u]&~np.isin(u,np.concatenate(G)); X=[]
        for z in Z: x=np.zeros((10,len(u)),np.float32); x[:,np.searchsorted(u,z["i"])]=z["C"]; X.append(x[:,keep])
        Q=[np.flatnonzero(z["late"]<=LIM) for z in Z]; n=min(map(len,Q)); r=dict(type=t,quietA=len(Q[0]),quietB=len(Q[1]))
        if n>=4 and min((x[q].mean(0)>=5).sum() for x,q in zip(X,Q))>=20:
            h=n//2; top=lambda y:set(np.lexsort((rng.random(y.shape[1]),-y.sum(0)))[:20])
            for k,P in (("all",[np.arange(10)]*2),("quiet",Q)):
                e=[]
                for _ in range(200):
                    a,b=[rng.permutation(p)[:2*h] for p in P]; T=[top(X[0][a[:h]]),top(X[0][a[h:]]),top(X[1][b[:h]]),top(X[1][b[h:]])]; o=lambda i,j:len(T[i]&T[j])/20; e.append((o(0,1)+o(2,3))/2-(o(0,2)+o(0,3)+o(1,2)+o(1,3))/4)
                r[k]=np.mean(e)
        rows.append(r)
    d=pd.DataFrame(rows); d.to_csv(OUT+"quiet.csv",index=False); print(d.round(3).to_string()); g=d.dropna()
    def ci(x): z=x.to_numpy()[np.random.default_rng(1).integers(0,len(x),(10000,len(x)))].mean(1); return "%.3f [%.3f, %.3f]"%(x.mean(),*np.percentile(z,[2.5,97.5]))
    print("inputs",len(g),"all trials",ci(g["all"]),"| quiet only",ci(g.quiet),"| mixed inputs only",len(q:=g[(g.quietA<10)|(g.quietB<10)]),ci(q["all"]),ci(q.quiet)); print("inputs with <4 quiet trials",int((d[["quietA","quietB"]].min(axis=1)<4).sum()))
