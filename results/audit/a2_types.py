"""Own type-rate extraction: per run, trials x types x (left,right) summed rates; saved to scratch in results/audit/tr_*.npz"""
import numpy as np,pandas as pd,json,glob,os
T=pd.read_csv("results/matched_types_conservative.csv"); names=T.cell_type.to_numpy(object); ix={t:i for i,t in enumerate(names)}
cnt={};loc=set()
for b in("fafb","banc","male"):
    n=pd.read_feather(f"data/derived/pilot/{b}_nodes.feather"); al=n.alln.to_numpy(); c=n.type.map(ix).fillna(-1).astype(int).to_numpy(); s=n.side.map({"left":0,"right":1}).fillna(-1).astype(int).to_numpy(); loc|=set(names[c[al&(c>=0)]]); good=(c>=0)&(s>=0); cnt[b]=np.bincount(c[good]*2+s[good],minlength=2*len(names)).reshape(-1,2)
    ch=json.load(open(f"results/fix-topk/choice_{b}.json")); ty=n.type.to_numpy(object); K=[];V=[];W=[]
    for d,pat in(("runs",f"{b}__*"),("taste",f"{b}__*")):
        for f in sorted(glob.glob(f"data/derived/topk/{d}/{pat}.npz")):
            p=os.path.basename(f)[:-4].split("__"); t=p[2]; fx=p[3] if d=="runs" else "taste"
            if fx=="none": continue
            z=np.load(f); i=z["i"]; C=z["C"]; ok=~al[i]&~((ty[i]==t)&(s[i]>=0)); tot=C[:,ok].sum(1).max(); g=ok&good[i]; k=c[i[g]]*2+s[i[g]]
            v=np.array([np.bincount(k,x[g],2*len(names)) for x in C],np.float32).reshape(10,-1,2); K.append("|".join((p[1],t,"match" if fx==ch["dose"] else fx))); V.append(v); W.append(tot)
            if fx==ch["dose"]=="tire_0.5_500": pass
    V=np.array(V); a=V.any((0,1,3)); np.savez_compressed(f"results/audit/tr_{b}.npz",K=K,W=W,T=np.flatnonzero(a),V=V[:,:,a]); print(b,V.shape,a.sum(),(cnt[b]==0).any(1).sum())
np.savez("results/audit/tr_meta.npz",names=names.astype(str),loc=np.array(sorted(loc)),**cnt)
