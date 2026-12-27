"""Does the quiet-trial result depend on list size k or on the persistence limit? Not pre-specified. Same 17 inputs and method as v2_quiet.py report."""
import sys; sys.argv=["v2.py","none","male"]; exec(open("scripts/v2.py").read().split('if part=="cal":')[0])
FF=("removed","tire_0.5_500"); KS=(5,10,20,30,50,100); rows=[]; late=[]; S17=set(pd.read_csv(OUT+"quiet.csv").dropna().type)
ov=lambda a,b,k:len(set(a[:k])&set(b[:k]))/k
for t in NEW:
    Z=[np.load(f"{V}quiet_male_{t}_{f}.npz") for f in FF]; late+=[(t,f,int(x)) for f,z in zip(FF,Z) for x in z["late"]]
    u=np.union1d(Z[0]["i"],Z[1]["i"]); G,_=m.stim(t); keep=~m.al[u]&~np.isin(u,np.concatenate(G)); X=[]
    for z in Z: x=np.zeros((10,len(u)),np.float32); x[:,np.searchsorted(u,z["i"])]=z["C"]; X.append(x[:,keep])
    for lim in (500,2000,10000,50000):
        Q=[np.flatnonzero(z["late"]<=lim) for z in Z]; n=min(map(len,Q))
        if n<4: continue
        act=min((x[q].mean(0)>=5).sum() for x,q in zip(X,Q)); h=n//2; rng=np.random.default_rng(5)
        if act<20: continue
        for name,P in (("all",[np.arange(10)]*2),("quiet",Q)):
            e=np.zeros(len(KS))
            for _ in range(400):
                a,b=[rng.permutation(p)[:2*h] for p in P]; T=[np.lexsort((rng.random(X[0].shape[1]),-y.sum(0)))[:100] for y in (X[0][a[:h]],X[0][a[h:]],X[1][b[:h]],X[1][b[h:]])]
                e+=[(ov(T[0],T[1],k)+ov(T[2],T[3],k))/2-(ov(T[0],T[2],k)+ov(T[0],T[3],k)+ov(T[1],T[2],k)+ov(T[1],T[3],k))/4 for k in KS]
            rows+=[(t,lim,name,k,act,v) for k,v in zip(KS,e/400)]
d=pd.DataFrame(rows,columns="type limit trials k active change".split()); d.to_csv(OUT+"sensitivity.csv",index=False)
def ci(x): z=np.asarray(x)[np.random.default_rng(1).integers(0,len(x),(10000,len(x)))].mean(1); return "%.3f [%.3f, %.3f]"%(np.mean(x),*np.percentile(z,[2.5,97.5]))
def show(g,l):
    w=g.pivot(index="type",columns="trials",values="change"); print(l,"inputs",len(w),"| all",ci(w["all"]),"| quiet",ci(w.quiet),"| drop",ci(w["all"]-w.quiet))
for k in KS: show(d[(d.limit==2000)&(d.k==k)&(d.active>=k)],f"k={k}")
for l in (500,2000,10000,50000): show(d[(d.limit==l)&(d.k==20)],f"limit={l}")
L=np.array([x[2] for x in late]); print("trials",len(L)); E=[-1,0,100,500,1000,1500,2000,3000,5000,10000,20000,40000,60000,100000,10**7]; print({f"{a}-{b}":int(((L>a)&(L<=b)).sum()) for a,b in zip(E,E[1:])}); s=np.sort(L); print("largest at or below 2000:",s[s<=2000].max(),"next above:",s[s>2000][:8])
