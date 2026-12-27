"""Pilot networks, node tables and stimuli. See results/pilot/design.md"""
import numpy as np,pandas as pd,json
R="external/Drosophila_brain_model/"; O="data/derived/pilot/"; T=pd.read_csv("results/matched_types_conservative.csv").cell_type; anchors=set(T)
def nodes(b):
    if b=="fafb":
        ids=pd.read_csv(R+"Completeness_783.csv",index_col=0).index
        m=pd.read_feather("data/raw/fafb_783/meta.feather").assign(i=lambda d:d.fafb_783_id.astype("int64")).drop_duplicates("i").set_index("i").reindex(ids).reset_index(drop=True)
        ty,nt,al=m.cell_type,m.neurotransmitter_predicted,m.cell_class=="antennal_lobe_local_neuron"
    elif b=="banc":
        m=pd.read_feather("data/derived/banc_nodes.feather"); ty,nt,al=m.cell_type,m.neurotransmitter_predicted,m.cell_class.fillna("").str.contains("antennal_lobe_local")
    else:
        m=pd.read_feather("data/derived/male_nodes.feather"); A=pd.read_feather("data/raw/malecns_v1.0/annotations.feather").drop_duplicates("bodyId").set_index("bodyId").reindex(m.bodyId)
        fafb=set(pd.read_feather("data/raw/fafb_783/meta.feather",columns=["cell_type"]).cell_type.dropna())
        fw=A.flywireType.where(~A.flywireType.fillna(",").str.contains(",")).reset_index(drop=True); ty=m.type.where(m.type.isin(fafb)).fillna(fw)
        m["side"]=m.side.fillna(A.instance.str.extract(r"_([LR])$")[0].reset_index(drop=True).map({"L":"left","R":"right"})); nt,al=m.nt,m["class"]=="ALLN"
    nt=nt.astype("object").fillna("").astype(str).str.lower()
    return pd.DataFrame(dict(type=ty.where(ty.isin(anchors)),side=m.side.where(m.side.isin(["left","right"])),glu=nt.str.contains("glutamate")&~nt.str.contains("gaba"),alln=al.astype(bool)))
SRC=dict(fafb="net783",banc="banc",male="male"); ND={}; info=[]
for b,s in SRC.items():
    n=nodes(b); x=open(f"data/derived/{s}.bin","rb"); N,M=np.fromfile(x,np.int64,2); ptr=np.fromfile(x,np.int64,N+1); post=np.fromfile(x,np.int32,M); w=np.fromfile(x,np.float32,M); x.close(); assert N==len(n)
    pre=np.repeat(np.arange(N,dtype=np.int32),np.diff(ptr)); a=np.abs(w); n["outsyn"]=np.bincount(pre,a,N); mean=a.sum()/N
    if b=="fafb": REF=mean
    neg=np.zeros(N,bool); neg[pre[w<0]]=True; n["exc"]=~neg; n["strength"]=n.outsyn/mean; ND[b]=n; n.to_feather(O+b+"_nodes.feather")
    flip=(n.glu.to_numpy()&neg)[pre]
    for th in (1,5):
        k=a>=th; p,q,v,s0,fl=pre[k],post[k],a[k],np.sign(w[k]),flip[k]; P=np.concatenate([[0],np.cumsum(np.bincount(p,minlength=N))]).astype(np.int64)
        for sc in ("raw","frac"):
            z=v if sc=="raw" else v/np.bincount(q,v,N)[q]; z=z*(REF*N/z.sum())
            for g in ("inh","exc"):
                y=(z*np.where(fl&(g=="exc"),-s0,s0)).astype(np.float32)
                with open(f"{O}{b}_{th}_{sc}_{g}.bin","wb") as h: np.array([N,len(y)],np.int64).tofile(h); P.tofile(h); q.tofile(h); y.tofile(h)
        info.append((b,th,N,len(v),round(v.sum()/a.sum(),3),round(float(flip.mean()),3)))
print(pd.DataFrame(info,columns="data min N connections syn_kept glu_conn_frac".split()).to_string(index=False)); print("ref mean synapses",round(REF))
F=pd.read_feather("data/raw/fafb_783/meta.feather"); fn=F[F.cell_type.isin(anchors)&F.super_class.eq("sensory")].groupby("cell_type").cell_function.agg(lambda s:s.mode().iloc[0] if s.notna().any() else "")
rows=[]
for t,f in fn.items():
    if f not in ("gustatory","tactile","olfactory","thermosensory","hygrosensory"): continue
    c=[(int(((n.type==t)&(n.side==s)).sum()),n.strength[(n.type==t)&(n.side==s)].sum()) for n in ND.values() for s in ("left","right")]
    k,S=np.array([x[0] for x in c]),np.array([x[1] for x in c]); r=100*np.exp(np.log(np.maximum(S,1e-9)).mean())/np.maximum(S,1e-9)
    rows.append(dict(type=t,sense=f,ok=bool(k.min()>=2 and r.min()>=25 and r.max()<=250),cells="/".join(map(str,k)),rates=[round(float(q),1) for q in r]))
S=pd.DataFrame(rows); print(S.groupby("sense").ok.agg(["size","sum"]).to_string()); rng=np.random.default_rng(2026)
def pick(mask,n): e=sorted(S[mask&S.ok].type); return list(rng.choice(e,min(n,len(e)),replace=False))
main=pick(S.sense=="gustatory",7)+pick(S.sense=="tactile",3); hot=pick(S.sense=="olfactory",2)+pick(S.sense=="thermosensory",1)+pick(S.sense=="hygrosensory",1)
S["arm"]=np.where(S.type.isin(main),"main",np.where(S.type.isin(hot),"fix","")); S.to_json(O+"stimuli.json",orient="records"); print(S[S.arm!=""].to_string())
print("matched readout types present on both sides",{b:int((n.dropna(subset=["type","side"]).groupby("type").side.nunique()==2).sum()) for b,n in ND.items()})
