"""Transfer check at gain 1.0 with the corrected rule. usage: v2_common.py MAP"""
import sys; b=sys.argv[1]; sys.argv=["v2.py","none",b]
src=open("scripts/v2.py").read().split('if part=="cal":')[0]; exec(src)
F=OUT+f"common_{b}.csv"; r=pd.read_csv(F).values.tolist() if os.path.exists(F) else []; done={(x[1],x[2]) for x in r}
for t in NEW:
    for f in ("removed","flipped","tire_0.5_500"):
        if (t,f) in done: continue
        C,l,s=sim(t,f,1.0,3,"common"); r.append([b,t,f,s.mean(),s.max(),l.max()]); pd.DataFrame(r,columns="map type fix total worst late".split()).to_csv(F,index=False)
d=pd.DataFrame(r,columns="map type fix total worst late".split()); print(b,len(d),d.assign(run=d.late>LIM).groupby("fix").run.sum().to_dict(),flush=True)
