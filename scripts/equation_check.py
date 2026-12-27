"""Integrate the paper's written equations directly (no simulator code) on a small random network and compare every spike with lif.exe."""
import numpy as np,subprocess,os,tempfile
S=tempfile.mkdtemp(); r=np.random.default_rng(3); N=60; dt=.1; T=6000; w0,gam,U,tr=.275,1.4,.5,500.; C=np.where(r.random((N,N))<.3,r.integers(5,60,(N,N)),0); np.fill_diagonal(C,0); s=np.where(r.random(N)<.25,-1,1); W=(C*s[:,None]).astype(np.float32)
ptr=np.r_[0,np.cumsum((C>0).sum(1))]; pre,post=np.nonzero(C)
with open(S+"/n.bin","wb") as f: np.array([N,len(post)],np.int64).tofile(f); ptr.astype(np.int64).tofile(f); post.astype(np.int32).tofile(f); W[pre,post].tofile(f)
stim={k:sorted(r.choice(np.arange(5,T,7),120,replace=False)) for k in range(5)}; dep=set(range(5,25))   # cells 0-4 are driven
with open(S+"/i.txt","w") as f: f.write(f"trials 1 steps {T}\n"+"".join(f"F 0 {t} {k}\n" for t,k in sorted((t,k) for k in stim for t in stim[k]))+"".join(f"E {j} {U} {tr}\n" for j in dep))
subprocess.run([os.path.abspath("bin/lif.exe"),S+"/n.bin",S+"/i.txt",S+"/o.bin","1","0",str(w0*gam)],check=True); sim=set(map(tuple,np.fromfile(S+"/o.bin",np.int32).reshape(-1,3)[:,1:].tolist()))
v=np.zeros(N); g=np.zeros(N); x=np.ones(N); until=np.full(N,-1); arr={}; got=set(); F={(t,k) for k in stim for t in stim[k]}
for t in range(T):
    a,b=np.exp(-dt/20),np.exp(-dt/5); v,g=v*a+g*(5/(20-5))*(a-b),g*b       # exact solution of eq 1
    x=1-(1-x)*np.exp(-dt/tr) if t else x                                     # recovery, eq 3
    sp=[i for i in range(N) if (v[i]>7 and i>4) or (t,i) in F]
    for i in sp: got.add((t,i)); arr.setdefault(t+18,[]).append((i,x[i] if i in dep else 1.)); x[i]*=(1-U) if i in dep else 1; until[i]=t+22 if i>4 else -1
    for j,xj in arr.pop(t,[]):
        k=(until<=t); g[k]+=gam*w0*s[j]*C[j][k]*xj                          # eq 2, ignored while refractory
    v[sp]=0; g[sp]=0
print("spikes simulator",len(sim),"from written equations",len(got),"differences",len(sim^got),"| from undriven cells",sum(i>4 for _,i in sim))
