"""Corrected rerun, results/fix-topk-v2/design.md. usage: v2.py cal MAP | test MAP | taste MAP"""
import sys; sys.path.insert(0,"scripts")
from topk_lib import *
import topk_lib as L
part,b=sys.argv[1],sys.argv[2]; m=Map(b); V=D+"v2/"; OUT="results/fix-topk-v2/"; ON,TOT=10500,13500; LIM=2000
A={s["type"]:s for s in json.load(open(O+"stimuli.json")) if s["ok"] and s["sense"] in("gustatory","tactile")}; L.ST.update(A)
def sim(t,f,g,T,salt,th=4):
    G,hz=m.stim(t); st=np.concatenate(G); tag=f"v2_{salt}_{b}_{t}_{f}_{g}"; i,o=V+tag+".txt",V+tag+".tmp"
    with open(i,"w") as h: h.write(f"trials {T} steps {TOT}\n"+"".join(f"P {q} {r}\n" for a,r in zip(G,hz) for q in a)+m.fix(f)+f"O {ON}\n")
    subprocess.run([os.path.abspath("bin/lif.exe"),f"{O}{b}_1_raw_inh.bin",i,o,str(th),str(int.from_bytes(hashlib.md5(tag.encode()).digest()[:4],"little")),str(.275*g)],check=True); x=np.fromfile(o,np.int32).reshape(-1,3); os.remove(i); os.remove(o)
    ok=~m.al.copy(); ok[st]=False; late=np.bincount(x[(x[:,1]>=TOT-1000)&ok[x[:,2]],0],minlength=T)*10; y=x[(x[:,1]>=500)&(x[:,1]<ON)]; C=np.bincount(y[:,0].astype(np.int64)*m.N+y[:,2],minlength=T*m.N).reshape(T,-1).astype(np.uint16); return C,late,C[:,ok].sum(1)
if part=="cal":
    F=OUT+f"calibration_{b}.csv"; r=[]; start={"fafb":1.4,"banc":.7,"male":1.4}[b]; save=lambda:pd.DataFrame(r,columns="map gain type fix total worst late".split()).to_csv(F,index=False); g0=None
    def go(g,t,f): C,l,s=sim(t,f,g,3,"cal"); r.append((b,g,t,f,s.mean(),s.max(),l.max())); save(); return l.max()
    for g in [x for x in (1.4,1.2,1.,.85,.7,.6) if x<=start]:
        if not any(go(g,t,f)>LIM for f in (("removed","flipped") if b=="banc" else ("tire_0.5_500","removed","flipped")) for t in SEEN): g0=g; break
    assert g0; DO=[f"tire_{u}_{t}" for u in (.5,.8,.95) for t in (500,2000)]
    for f in (DO if b=="banc" else DO[1:]):
        for t in SEEN: go(g0,t,f)
    d=pd.DataFrame(r,columns="map gain type fix total worst late".split()); d=d[d.gain==g0]; p=d.pivot(index="type",columns="fix",values="total"); bad=d.groupby("fix").late.max(); DO=[f for f in DO if bad[f]<=LIM]; q=np.log(p[DO].median()/p["removed"].median()); f=q.abs().idxmin(); json.dump(dict(gain=g0,dose=f,ratio=float(np.exp(q[f]))),open(OUT+f"choice_{b}.json","w")); print(b,"gain",g0,"dose",f,"ratio",round(float(np.exp(q[f])),2),"| max late",d.late.max(),flush=True); print(p.median().round(0).to_dict())
else:
    if part=="test": c=json.load(open(OUT+f"choice_{b}.json")); J=[(t,f,c["gain"]) for t in NEW for f in dict.fromkeys(("removed","flipped","tire_0.5_500",c["dose"]))]
    else: J=[(t,"none",1.0) for t in sorted(A)]
    for t,f,g in J:
        o=f"{V}{b}__{g}__{t}__{f}.npz"
        if os.path.exists(o): continue
        C,l,s=sim(t,f,g,10,part); i=np.flatnonzero(C.any(0)); np.savez_compressed(o+".part.npz",i=i.astype(np.int32),C=C[:,i],late=l,dur=1.); os.replace(o+".part.npz",o)
    print(b,part,"done",len(J),flush=True)
