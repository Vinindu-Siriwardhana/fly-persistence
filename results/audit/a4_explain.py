import sys; sys.path.insert(0,"results/audit")
from a3_maps import *
import os
T=pd.read_csv("results/matched_types_conservative.csv").set_index("cell_type").loc[names]; lo=np.min([CN[b].min(1) for b in BS],0); hi=np.max([CN[b].max(1) for b in BS],0)
print("types min count per side 1:",(lo==1).sum(),">=2",(lo>=2).sum(),">=3",(lo>=3).sum(),"any zero",(lo==0).sum(),"t4",T.t4_count_ok.sum(),"t5",T.t5_single_pair.sum())
# direct drive: share of each type's input synapses from stimulated cells, and mean syn per cell (units: equalised synapses)
fn="results/audit/direct.npz"
if not os.path.exists(fn):
    o={}
    for b in BS:
        n=pd.read_feather(f"data/derived/pilot/{b}_nodes.feather"); c=n.type.map(ix).fillna(-1).astype(int).to_numpy().copy(); sd=n.side.notna().to_numpy(); c[~sd]=-1
        with open(f"data/derived/pilot/{b}_1_raw_inh.bin","rb") as f: N,Mm=np.fromfile(f,np.int64,2); ptr=np.fromfile(f,np.int64,N+1); post=np.fromfile(f,np.int32,Mm); w=np.abs(np.fromfile(f,np.float32,Mm))
        for t in SM+TT:
            v=np.zeros(nT)
            for i in np.flatnonzero(c==ix[t]): p=post[ptr[i]:ptr[i+1]]; k=c[p]; g_=k>=0; v+=np.bincount(k[g_],w[ptr[i]:ptr[i+1]][g_],nT)
            o[b+"|"+t]=(v/np.maximum(CN[b].sum(1),1)).astype(np.float32)
        del post,w
    np.savez_compressed(fn,**o)
dd=dict(np.load(fn)); dm=lambda th:(lambda t:np.max([dd[b+"|"+t] for b in BS],0)<th)
sens=T.super_class.str.contains("sensory").to_numpy()
masks=dict(all=base,t4_counts_within_2x=base&T.t4_count_ok.to_numpy(bool),single_pair=base&T.t5_single_pair.to_numpy(bool),min2cells=base&(lo>=2),no_sensory=base&~sens)
for nm,m in masks.items():
    for K in(20,10): summ(table("main",F,SM,K,mask=m),f"SMELL main {nm} top{K}")
    summ(table("1.0",("taste",),TT,10,mask=m),f"TASTE 1.0 {nm} top10")
for th in(1,5):
    summ(table("main",F,SM,10,tmask=dm(th)),f"SMELL main indirect<{th} top10"); summ(table("main",F,SM,20,tmask=dm(th)),f"SMELL main indirect<{th} top20"); summ(table("1.0",("taste",),TT,10,tmask=dm(th)),f"TASTE indirect<{th} top10")
