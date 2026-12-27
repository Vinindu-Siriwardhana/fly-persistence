"""Total firing rate over time, all 30 trials of the 2 s test. Reads results/fix-topk-v2/timecourse_*.csv"""
import numpy as np,pandas as pd,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK,SEC,GRID,AX="#191919","#666666","#e7e7e7","#c2c2c2"; HI,LO="#f47230","#257de0"
plt.rcParams.update({"font.family":"Arial","font.size":9,"axes.edgecolor":AX,"axes.labelcolor":SEC,"xtick.color":SEC,"ytick.color":SEC,"axes.spines.top":False,"axes.spines.right":False,"text.color":INK,"svg.fonttype":"none"})
d=pd.concat(pd.read_csv(f"results/fix-topk-v2/timecourse_{k}.csv") for k in range(3)); d["b"]=d.ms//50*50
r=d.groupby(["type","trial","late","b"]).spikes.sum().mul(20).reset_index(name="rate"); order=r.drop_duplicates(["type","trial"]).assign(h=lambda x:x.late>2000).groupby("type").h.sum().sort_values(ascending=False,kind="stable").index
f,A=plt.subplots(2,3,figsize=(6.6,4.3),sharex=True,sharey=True)
for a,t in zip(A.flat,order):
    g=r[r.type==t]; n=0
    for _,q in sorted(g.groupby("trial"),key=lambda z:-z[1].late.iloc[0]):
        hi=q.late.iloc[0]>2000; n+=hi; a.plot(q.b/1000+.025-1.05,q.rate.clip(lower=30),color=HI if hi else LO,lw=1.1 if hi else 1.4,ls="-" if hi else (0,(4,1.3)),alpha=.9,solid_joinstyle="round",zorder=2 if hi else 3)
    a.axvspan(-1.05,0,color="#f3f3f3",lw=0,zorder=0); a.axvline(0,color=SEC,lw=.8,zorder=1); a.set_yscale("log"); a.set_ylim(25,2e5); a.set_xlim(-1.05,2); a.set_xticks([-1,0,1,2]); a.set_yticks([30,100,1000,10000,100000],["0","100","1,000","10,000","100,000"]); a.minorticks_off(); a.grid(axis="y",color=GRID,lw=.6); a.set_axisbelow(True); a.tick_params(length=0)
    a.set_title(f"{t.replace('ORN_','')}: {n} of 5 persisted",fontsize=9,loc="left",color=INK)
A[0,0].text(-.52,45,"smell on",ha="center",fontsize=8,color=SEC); A[0,0].text(1,45,"smell off",ha="center",fontsize=8,color=SEC)
H=[plt.Line2D([],[],color=HI,lw=1.6),plt.Line2D([],[],color=LO,lw=1.6,ls=(0,(4,1.3)))]; f.legend(H,["Persistent trials","Trials below the limit"],frameon=False,loc="upper center",ncol=2,bbox_to_anchor=(.53,1.0),fontsize=8.5)
f.supxlabel("Time from the end of the smell input (s)",fontsize=9,color=SEC); f.supylabel("Total firing rate (spikes/s)",fontsize=9,color=SEC); f.tight_layout(rect=(0,0,1,.95),w_pad=1.2)
for e in ("png","svg"): f.savefig(f"paper/figures/fig2_timecourse.{e}",dpi=300,facecolor="white")
print(order.tolist(),"zero bins",int((r.rate==0).sum()),"peak",r.rate.max())
