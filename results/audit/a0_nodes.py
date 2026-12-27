import pandas as pd,numpy as np,json
st=json.load(open("data/derived/pilot/stimuli.json")); T=pd.read_csv("results/matched_types_conservative.csv"); print("strict types",len(T),T.cell_type.nunique(),T.columns.tolist())
print(pd.Series([(s['sense'],s['ok'],s['arm']) for s in st]).value_counts())
olf=[s for s in st if s['ok'] and s['sense']=='olfactory']; tt=[s for s in st if s['ok'] and s['sense'] in('gustatory','tactile')]
print("olf ok",len(olf),"taste/touch",len(tt),"pilot main",[s['type'] for s in st if s['arm']=='main'])
for k,b in enumerate(["fafb","banc","male"]):
    n=pd.read_feather(f"data/derived/pilot/{b}_nodes.feather"); al=n.alln; X=n.alln&n.exc
    print("\n",b,len(n),"side",n.side.value_counts(dropna=False).to_dict(),"typed",n.type.notna().sum(),"ALLN",int(al.sum()),"exc ALLN",int(X.sum()),"out strength of exc ALLN",round(n.strength[X].sum(),1),"of ALLN",round(n.strength[al].sum(),1),"glu",int((al&n.glu).sum()))
    print("  exc ALLN types",n[X].type.value_counts(dropna=False).head(12).to_dict())
    bad=[];rng=[]
    for s in olf+tt:
        c=(n.type==s['type']); u=(c&n.side.isna()).sum()
        if u: bad.append((s['type'],int(u),int(c.sum())))
        for q,sd in enumerate(("left","right")):
            rng.append((s['type'],n.strength[c&(n.side==sd)].sum()*s['rates'][2*k+q]))
    print("  unsided cells of stim type",bad); d=pd.DataFrame(rng,columns=["t","S"]).groupby("t").S.agg(["min","max"]); d["r"]=d["max"]/d["min"]; print("  side mismatch max ratio",round(d.r.max(),4)); globals().setdefault("D",{})[b]=d["max"]
d=pd.DataFrame(D); print("cross map mismatch",(d.max(axis=1)/d.min(axis=1)).max())
f=pd.read_feather("data/derived/pilot/fafb_nodes.feather")
