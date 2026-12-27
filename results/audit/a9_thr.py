import sys; sys.path.insert(0,"results/audit")
import a3_maps as A
from a3_maps import *
r=pd.read_csv("results/audit/a1_runs_main.csv"); o=pd.read_csv("results/audit/a1_pairs_main.csv"); w=r.set_index(["map","type","fix"]).worst
for thr in(1e5,5e4):
    o["ok"]=[max(w[m,t,p.split("|")[0]],w[m,t,p.split("|")[1]])<=thr for m,t,p in zip(o["map"],o.type,o.pair)]
    for pr in("removed|match","removed|std"):
        q=o[o.ok&(o.pair==pr)]; c=q.groupby("type").size(); S_=c.index[c==3]; print(thr,pr,"common",len(S_),{b:(int((q["map"]==b).sum()),ci(q[q["map"]==b].ex) if (q["map"]==b).sum()>2 else "", ci(q[(q["map"]==b)&q.type.isin(S_)].ex) if len(S_)>2 else "") for b in BS})
# taste per-trial totals 50-100k
print("taste runs with worst 50-100k",[(b,k,int(v)) for (b,k),v in W.items() if "taste" in k and 5e4<v<=1e5])
print("smell gain1.0 50-100k",[(b,k,int(v)) for (b,k),v in W.items() if k.startswith("1.0") and "taste" not in k and 5e4<v<=1e5])
for k in list(A.W):
    if 5e4<A.W[k]<=1e5: A.W[k]=2e5
summ(table("main",F,SM,20),"SMELL main top20, 50k threshold"); summ(table("main",F,SM,10),"SMELL main top10, 50k threshold")
