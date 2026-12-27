import pandas as pd,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK,SEC,GRID,AX="#191919","#666666","#e7e7e7","#c2c2c2"
plt.rcParams.update({"font.family":"Arial","font.size":9,"axes.edgecolor":AX,"axes.labelcolor":SEC,"xtick.color":SEC,"ytick.color":INK,"axes.spines.top":False,"axes.spines.right":False,"text.color":INK,"svg.fonttype":"none"})
d=pd.read_csv("results/fix-topk-v2/quiet.csv").dropna().sort_values("all").reset_index(drop=True); assert len(d)==17
f,a=plt.subplots(figsize=(6.2,4.6)); y=d.index+1.6
a.hlines(y,d.quiet,d["all"],color=AX,lw=1.2,zorder=1); a.scatter(d["all"],y,s=42,color="#f47230",edgecolor="white",lw=1,zorder=3,label="All trials"); a.scatter(d.quiet,y,s=42,marker="s",color="#257de0",edgecolor="white",lw=1,zorder=4,label="Trials that fell quiet")
for c,col,mk in (("all","#f47230","o"),("quiet","#257de0","s")): a.scatter([d[c].mean()],[0],s=95,marker=mk,color=col,edgecolor="white",lw=1,zorder=4); a.text(d[c].mean()+.02,0,f"{d[c].mean():.2f}",va="center",fontsize=9)
a.axhline(.8,color=GRID,lw=.8); a.set_yticks([0]+list(y),["Mean"]+[t.replace("ORN_","") for t in d.type]); a.tick_params(length=0); a.axvline(0,color=AX,lw=1); a.grid(axis="x",color=GRID,lw=.6); a.set_axisbelow(True); a.set_ylabel("Smell input (glomerulus)"); a.set_xlabel("Extra change in the 20 leading cells, beyond repeating the same stabiliser"); a.legend(frameon=False,loc="lower center",bbox_to_anchor=(.45,1),ncol=2,fontsize=8.5)
for e in ("png","svg"): f.savefig(f"paper/figures/fig1_quiet.{e}",dpi=300,bbox_inches="tight",facecolor="white")
