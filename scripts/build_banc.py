"""BANC v888, v3 synapses -> simulator network. Sign rule as Shiu: GABA/glutamate -1, all else (incl. unknown) +1."""
import numpy as np,pandas as pd
B=pd.read_feather("data/raw/banc_888/meta.feather"); B=B[(B.super_class!="glia")&~B.status.fillna("").str.contains("GLIA|NOT_A_NEURON|TRACHEA")&((B.proofread=="TRUE")|(B.roughly_proofread=="TRUE"))].reset_index(drop=True)
I=lambda s:s.fillna("").str.contains("gaba|glutamate").to_numpy(); B["sgn"]=np.where(I(B.neurotransmitter_predicted),-1,1); B["sgn_ver"]=np.where(B.neurotransmitter_verified.notna(),np.where(I(B.neurotransmitter_verified),-1,1),B.sgn)
ix=pd.Series(B.index,index=B.banc_888_id); e=pd.read_feather("data/raw/banc_888/edgelist_v3.feather",columns=["pre","post","count"]); a=e.pre.map(ix); b=e.post.map(ix); ok=(a.notna()&b.notna()).to_numpy()
a=a[ok].to_numpy(np.int64); b=b[ok].to_numpy(np.int32); w=e["count"].to_numpy(np.float32)[ok]; o=np.argsort(a,kind="stable"); a,b,w=a[o],b[o],w[o]; N=len(B)
def save(f,b,w):
    with open(f,"wb") as h: np.array([N,len(a)],np.int64).tofile(h); np.concatenate([[0],np.cumsum(np.bincount(a,minlength=N))]).astype(np.int64).tofile(h); b.astype(np.int32).tofile(h); w.astype(np.float32).tofile(h)
save("data/derived/banc.bin",b,w*B.sgn.to_numpy()[a]); save("data/derived/banc_ver.bin",b,w*B.sgn_ver.to_numpy()[a]); r=np.random.default_rng(1).permutation(b); save("data/derived/banc_rew.bin",r,w*B.sgn.to_numpy()[a])
B["outsyn"]=np.bincount(a,weights=w,minlength=N); B[["banc_888_id","side","super_class","cell_class","cell_type","cell_function","cell_function_detailed","neurotransmitter_predicted","neurotransmitter_verified","sgn","sgn_ver","outsyn"]].to_feather("data/derived/banc_nodes.feather")
print("neurons",N,"connections",len(a),"synapses",int(w.sum()))
