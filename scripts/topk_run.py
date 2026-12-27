"""Test runs. usage: topk_run.py MAP main|common THREADS  (resumable)"""
import sys; sys.path.insert(0,"scripts")
from topk_lib import *
b,part,th=sys.argv[1],sys.argv[2],int(sys.argv[3]); m=Map(b); c=json.load(open(f"results/fix-topk/choice_{b}.json")); g=c["gain"] if part=="main" else 1.0; t0=time.time(); k=0
for t in NEW:
    for f in ("none","removed","flipped","tire_0.5_500",c["dose"]):
        o=f"{D}runs/{b}__{g}__{t}__{f}.npz"
        if os.path.exists(o): continue
        C=m.run(t,f,2 if f=="none" else 10,5500 if f=="none" else 10500,th,"test",g); i=np.flatnonzero(C.any(0)); np.savez_compressed(o+".part.npz",i=i.astype(np.int32),C=C[:,i],dur=.5 if f=="none" else 1.); os.replace(o+".part.npz",o); k+=1
print(b,part,"gain",g,"new runs",k,"s",round(time.time()-t0),flush=True)
