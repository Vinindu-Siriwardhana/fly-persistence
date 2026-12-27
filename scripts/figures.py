import numpy as np,pandas as pd,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R="results/fix-topk-v2/"; INK,SEC,GRID,AX="#191919","#666666","#e7e7e7","#c2c2c2"; COL=dict(fafb="#257de0",banc="#f47230",male="#00b894"); NM=dict(fafb="FlyWire",banc="BANC",male="Male CNS"); MK=dict(fafb="o",banc="s",male="^")
plt.rcParams.update({"font.family":"Arial","font.size":9,"axes.edgecolor":AX,"axes.labelcolor":SEC,"xtick.color":SEC,"ytick.color":INK,"axes.spines.top":False,"axes.spines.right":False,"text.color":INK,"svg.fonttype":"none"})
def ci(x): x=np.asarray(x,float); z=x[np.random.default_rng(1).integers(0,len(x),(10000,len(x)))].mean(1); return x.mean(),*np.percentile(z,[2.5,97.5])
def save(f,n): f.savefig(f"paper/figures/{n}.png",dpi=300,bbox_inches="tight",facecolor="white"); f.savefig(f"paper/figures/{n}.svg",bbox_inches="tight",facecolor="white"); plt.close(f)
r=pd.read_csv(R+"pairs_A.csv"); PR=[("removed|tire_match","Removed / depression, matched\n(main comparison)"),("removed|tire_std","Removed / depression, standard"),("removed|flipped","Removed / made inhibitory"),("flipped|tire_match","Made inhibitory / depression, matched")]
f,a=plt.subplots(figsize=(6.6,3.5))
for k,(p,l) in enumerate(PR):
    for j,b in enumerate(COL):
        q=r[(r.pair==p)&(r["map"]==b)&r.ok].ex20.dropna(); y=len(PR)-1-k+(1-j)*.22; m,lo,hi=ci(q); a.scatter(q,np.full(len(q),y)+np.random.default_rng(k*3+j).uniform(-.05,.05,len(q)),s=9,color=COL[b],alpha=.3,lw=0,zorder=2); a.plot([lo,hi],[y,y],color=COL[b],lw=2,zorder=3); a.scatter([m],[y],s=52,marker=MK[b],color=COL[b],edgecolor="white",lw=1.2,zorder=4,label=NM[b] if k==0 else None)
a.set_yticks(range(len(PR))[::-1],[l for _,l in PR]); a.tick_params(length=0); a.axvline(0,color=AX,lw=1); a.axvline(.2,color=SEC,lw=1,ls=(0,(3,3))); a.text(.205,3.52,"mark for a reshuffle",color=SEC,fontsize=8); a.set_xlabel("Extra change in the top 20 cells, beyond repeating the same stabiliser"); a.grid(axis="x",color=GRID,lw=.6); a.set_axisbelow(True); a.set_ylim(-.5,3.75); a.legend(frameon=False,loc="lower center",bbox_to_anchor=(.5,1.0),ncol=3,fontsize=8); save(f,"fig2_stabilisers")
f,a=plt.subplots(figsize=(5.6,2.4)); F=[("tire_0.5_500","Depression, standard"),("removed","Outputs removed"),("flipped","Made inhibitory")]
for j,b in enumerate(COL):
    c=pd.read_csv(R+f"common_{b}.csv"); assert len(c)==84
    for k,(x,l) in enumerate(F): v=int((c[c.fix==x].late>2000).sum()); y=len(F)-1-k+(1-j)*.25; a.barh(y,v,height=.2,color=COL[b],label=NM[b] if k==0 else None); a.text(v+.4,y,str(v),va="center",fontsize=8)
a.set_yticks(range(len(F))[::-1],[l for _,l in F]); a.tick_params(length=0); a.set_xlim(0,31); a.set_xlabel("Smell inputs with activity that outlasted the input, of 28"); a.grid(axis="x",color=GRID,lw=.6); a.set_axisbelow(True); a.legend(frameon=False,loc="lower center",bbox_to_anchor=(.5,1.0),ncol=3,fontsize=8); save(f,"fig3_transfer")
f,ax=plt.subplots(1,2,figsize=(6.8,2.9),sharey=True)
for a,(n,t,o,N) in zip(ax,[("smell","Smell (exploratory)",["repeat","fix","side","map"],["Repeat","Other\nstabiliser","Other\nside","Other\nmap"]),("taste","Taste and touch (mark set first)",["repeat","side","map"],["Repeat","Other\nside","Other\nmap"])]):
    d=pd.read_csv(R+f"maps_{n}_top10_A.csv").groupby("type")[o].mean(); X=np.arange(len(o))
    for v in d.to_numpy(): a.plot(X,v,color=AX,lw=.7,alpha=.7,zorder=1)
    for i,c in enumerate(o): m,lo,hi=ci(d[c]); a.plot([i,i],[lo,hi],color=COL["fafb"],lw=2,zorder=3); a.scatter([i],[m],s=52,color=COL["fafb"],edgecolor="white",lw=1.2,zorder=4); a.text(i+.1,m+.02,f"{m:.2f}",fontsize=8.5,zorder=5)
    a.set_xticks(X,N); a.set_xlim(-.3,len(o)-.55); a.set_title(f"{t}\n{len(d)} inputs",loc="left",fontsize=9); a.grid(axis="y",color=GRID,lw=.6); a.set_axisbelow(True); a.tick_params(length=0)
ax[0].set_ylim(0,1.05); ax[0].set_ylabel("Share of top 10 cell types in common"); f.tight_layout(); save(f,"fig4_maps")
