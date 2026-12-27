"""Calibration on the 8 already-seen smell types only. usage: topk_calibrate.py MAP
Step 1: highest gain with no runaway trial under fixes 1-3. Step 2: tiring dose closest in downstream spikes to fix 1."""
import sys; sys.path.insert(0,"scripts")
from topk_lib import *
b=sys.argv[1]; m=Map(b); F=f"results/fix-topk/calibration_{b}.csv"; C="map gain type fix active total worst_trial".split(); r=pd.read_csv(F).values.tolist() if os.path.exists(F) else []
def go(g,t,f):
    for x in r:
        if (x[1],x[2],x[3])==(g,t,f): return x
    c=m.run(t,f,2,5500,2,"cal",g).astype(float)/.5; c[:,np.concatenate(m.stim(t)[0])]=0; c[:,m.al]=0; a=c.mean(0); x=[b,g,t,f,int((a>=5).sum()),a.sum(),c.sum(1).max()]; r.append(x); pd.DataFrame(r,columns=C).to_csv(F,index=False); return x
ok=None
for g in (.6,.7,.85,1.,1.2,1.4):
    if any(go(g,t,f)[6]>1e5 for t in SEEN for f in ("removed","flipped","tire_0.5_500")): break
    ok=g
print(b,"gain",ok,flush=True)
if ok:
    D_=[f"tire_{u}_{t}" for u in (.5,.8,.95) for t in (500,2000)]
    for f in D_:
        for t in SEEN: go(ok,t,f)
    d=pd.DataFrame(r,columns=C); d=d[d.gain==ok]; print(d.groupby("fix")[["active","total"]].median().round(0).to_string(),flush=True); p=d.pivot(index="type",columns="fix",values="total"); q=np.log(p[D_].median()/p["removed"].median()); f=q.abs().idxmin(); rat=(p[f]/p["removed"]).round(2)
    json.dump(dict(gain=ok,dose=f,ratio_median=float(np.exp(q[f])),ratios=rat.to_dict()),open(f"results/fix-topk/choice_{b}.json","w"),indent=1); print(open(f"results/fix-topk/choice_{b}.json").read())
