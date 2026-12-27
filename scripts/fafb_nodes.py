"""Rebuild data/derived/pilot/fafb_nodes.feather (not redistributed: no clear reuse licence for the labels). Same steps as pilot_build.py."""
import numpy as np,pandas as pd
R="external/Drosophila_brain_model/"; anchors=set(pd.read_csv("results/matched_types_conservative.csv").cell_type)
ids=pd.read_csv(R+"Completeness_783.csv",index_col=0).index; N=len(ids)
m=pd.read_feather("data/raw/fafb_783/meta.feather").assign(i=lambda d:d.fafb_783_id.astype("int64")).drop_duplicates("i").set_index("i").reindex(ids).reset_index(drop=True)
nt=m.neurotransmitter_predicted.astype("object").fillna("").astype(str).str.lower()
n=pd.DataFrame(dict(type=m.cell_type.where(m.cell_type.isin(anchors)),side=m.side.where(m.side.isin(["left","right"])),glu=nt.str.contains("glutamate")&~nt.str.contains("gaba"),alln=(m.cell_class=="antennal_lobe_local_neuron").astype(bool)))
c=pd.read_parquet(R+"Connectivity_783.parquet",columns=["Presynaptic_Index","Excitatory x Connectivity"]); p=c.iloc[:,0].to_numpy(); w=c.iloc[:,1].to_numpy().astype(np.float32)
n["outsyn"]=np.bincount(p,np.abs(w),N); neg=np.zeros(N,bool); neg[p[w<0]]=True; n["exc"]=~neg; n["strength"]=n.outsyn/(np.abs(w).sum(dtype=np.float32)/N)
n.to_feather("data/derived/pilot/fafb_nodes.feather"); print("neurons",N)
