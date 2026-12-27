"""Male CNS v1.0 -> simulator network. Sign rule as Shiu: GABA/glutamate -1, all else (incl. unclear) +1. Neurons = Traced bodies with a superclass."""
import numpy as np,pandas as pd,pyarrow as pa
M=pd.read_feather("data/raw/malecns_v1.0/annotations.feather"); M=M[M.superclass.notna()&(M.status=="Traced")].drop_duplicates("bodyId").reset_index(drop=True)
n=pd.read_feather("data/raw/malecns_v1.0/nt.feather").set_index("body").reindex(M.bodyId); I=lambda s:s.astype("object").fillna("").astype(str).str.lower().str.contains("gaba|glutamate").to_numpy()
M["nt"]=n.consensus_nt.astype("object").to_numpy(); M["truth"]=n.ground_truth.astype("object").to_numpy(); M["sgn"]=np.where(I(n.consensus_nt),-1,1)
has=M.truth.notna()&~M.truth.astype(str).str.lower().isin(["none","","unclear","nan"]); M["truth"]=M.truth.where(has); M["sgn_ver"]=np.where(has,np.where(I(n.ground_truth),-1,1),M.sgn)
key=np.sort(M.bodyId.to_numpy()); ordr=np.argsort(M.bodyId.to_numpy()); N=len(M); A=[];B=[];W=[]; rows=0
with pa.memory_map("data/raw/malecns_v1.0/weights.feather") as f:
    r=pa.ipc.open_file(f)
    for k in range(r.num_record_batches):
        b=r.get_batch(k); p,q,w=(b.column(x).to_numpy(zero_copy_only=False) for x in ("body_pre","body_post","weight")); rows+=len(p)
        i=np.minimum(np.searchsorted(key,p),N-1); j=np.minimum(np.searchsorted(key,q),N-1); ok=(key[i]==p)&(key[j]==q)
        A.append(ordr[i[ok]].astype(np.int32)); B.append(ordr[j[ok]].astype(np.int32)); W.append(w[ok].astype(np.float32))
a,b,w=map(np.concatenate,(A,B,W)); assert len(np.unique(a.astype(np.int64)*N+b))==len(a),"duplicate pairs"
o=np.argsort(a,kind="stable"); a,b,w=a[o],b[o],w[o]
def save(f,b,w):
    with open(f,"wb") as h: np.array([N,len(a)],np.int64).tofile(h); np.concatenate([[0],np.cumsum(np.bincount(a,minlength=N))]).astype(np.int64).tofile(h); b.astype(np.int32).tofile(h); w.astype(np.float32).tofile(h)
sg=M.sgn.to_numpy(); save("data/derived/male.bin",b,w*sg[a]); save("data/derived/male_ver.bin",b,w*M.sgn_ver.to_numpy()[a]); save("data/derived/male_rew.bin",np.random.default_rng(1).permutation(b),w*sg[a])
M["outsyn"]=np.bincount(a,weights=w,minlength=N); M["side"]=M.somaSide.fillna(M.rootSide).map({"L":"left","R":"right"})
M[["bodyId","side","superclass","class","type","nt","truth","sgn","sgn_ver","outsyn"]].to_feather("data/derived/male_nodes.feather")
print("rows",rows,"neurons",N,"connections",len(a),"synapses",int(w.sum())); print("labels",M.nt.value_counts(dropna=False).to_dict(),"| truth",M.truth.value_counts().to_dict())
