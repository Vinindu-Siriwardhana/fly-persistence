"""Own recomputation of primary test, runaway counts, pair excesses. Writes a1_cells_{part}.csv, a1_runs_{part}.csv"""
import numpy as np,pandas as pd,json,sys,re,os,glob,time
t0=time.time(); SEEN8={"ORN_D","ORN_DC1","ORN_DL2d","ORN_DM1","ORN_DM5","ORN_VC1","ORN_VM2","ORN_VM7d"}
fc=pd.read_csv("results/fix-choice/fix_choice.csv"); used=set(fc.type)|set(pd.read_csv("results/fix-choice/topk.csv").type)
part=sys.argv[1]; runs=glob.glob("data/derived/topk/runs/*.npz"); inputs=sorted({os.path.basename(f).split("__")[2] for f in runs}); print(len(runs),"files",len(inputs),"inputs; overlap with fix_choice:",sorted(set(inputs)&used),"ORN in fix_choice",sorted(x for x in used if str(x).startswith("ORN")))
g=np.random.default_rng(777)
PERM=[g.permutation(10) for _ in range(30)]
def rank20(tot,k=20):           # random ties
    j=g.random(tot.size); return np.argsort(-(tot+j*1e-6),kind="stable")[:k]
out=[];R=[]
for b in("fafb","banc","male"):
    n=pd.read_feather(f"data/derived/pilot/{b}_nodes.feather"); al=n.alln.to_numpy(); ty=n.type.to_numpy(object); sided=n.side.notna().to_numpy(); N=len(n)
    ch=json.load(open(f"results/fix-topk/choice_{b}.json")); gain=ch["gain"] if part=="main" else 1.0
    for t in inputs:
        D={}
        for f,k in(("none","none"),("removed","removed"),("flipped","flipped"),("std","tire_0.5_500"),("match",ch["dose"])):
            z=np.load(f"data/derived/topk/runs/{b}__{gain}__{t}__{k}.npz"); i=z["i"]; C=z["C"]; stim=(ty[i]==t)&sided[i]; ok=~stim&~al[i]; tot=C[:,ok].sum(1)/float(z["dur"]); A=np.zeros((C.shape[0],N),np.uint16); A[:,i[ok]]=C[:,ok]; D[f]=A
            m=A.mean(0)/float(z["dur"]); R.append((b,gain,t,f,C.shape[0],float(z["dur"]),int((m>=5).sum()),tot.mean(),tot.max(),int((tot>1e5).sum()), int(((m>0)&(ty==t)).sum())))
        rr={r[3]:r for r in R[-5:]}
        for x,y in(("removed","match"),("removed","std"),("removed","flipped"),("flipped","match"),("flipped","std"),("std","match")):
            if min(rr[x][6],rr[y][6])<20 or rr[x][9] or rr[y][9]: continue
            u=np.flatnonzero(D[x].any(0)|D[y].any(0)); X,Y=D[x][:,u].astype(float),D[y][:,u].astype(float); w=[];bt=[];w1=[];w2=[]
            for p in PERM:
                q=g.permutation(10); a1,a2,b1,b2=[set(rank20(Z.sum(0))) for Z in(X[p[:5]],X[p[5:]],Y[q[:5]],Y[q[5:]])]
                w1.append(len(a1&a2)/20); w2.append(len(b1&b2)/20); bt.append(np.mean([len(a&c)/20 for a in(a1,a2) for c in(b1,b2)]))
            out.append((b,t,x+"|"+y,np.mean(w1),np.mean(w2),np.mean(bt),rr[y][7]/rr[x][7]))
    print(b,round(time.time()-t0),flush=True)
o=pd.DataFrame(out,columns="map type pair wA wB bt ratio".split()); o["ex"]=(o.wA+o.wB)/2-o.bt; r=pd.DataFrame(R,columns="map gain type fix trials dur active total worst nrun samelabel_active".split())
o.to_csv(f"results/audit/a1_pairs_{part}.csv",index=False); r.to_csv(f"results/audit/a1_runs_{part}.csv",index=False)
def ci(x): x=np.asarray(x); b=x[g.integers(0,len(x),(10000,len(x)))].mean(1); return "%.3f [%.3f, %.3f]"%(x.mean(),*np.percentile(b,[2.5,97.5]))
print(r.assign(rw=r.nrun>0).pivot_table(index="fix",columns="map",values="rw",aggfunc="sum")); print("runaway detail",r[(r.nrun>0)&(r.fix!="none")].groupby(["map","fix"]).nrun.apply(list).to_string() if part=="main" else "")
print("max worst among non-runaway",r[r.nrun==0].groupby("map").worst.max().to_dict(),"min among runaway",r[r.nrun>0].groupby("map").worst.min().to_dict())
for pr in o.pair.unique():
    q=o[o.pair==pr]; c=q.groupby("type").size(); S=c.index[c==3]; print("\n",pr,"common",len(S))
    for b in("fafb","banc","male"):
        d=q[q["map"]==b]; e=d[d.type.isin(S)]
        print("  ",b,"all n",len(d),ci(d.ex) if len(d)>2 else"","max %.2f"%d.ex.max() if len(d) else "","ratio %.2f"%d.ratio.median(),"| common",(ci(e.ex)+" within %.3f %.3f bt %.3f max %.2f within1.5 %.0f%%"%(e.wA.mean(),e.wB.mean(),e.bt.mean(),e.ex.max(),100*e.ratio.between(1/1.5,1.5).mean())) if len(e)>2 else "")
