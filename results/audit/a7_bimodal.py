import numpy as np,json
import pandas as pd,sys
sys.path.insert(0,"results/audit")
inp=sorted(set(pd.read_csv("results/audit/a1_runs_main.csv").type)); H={}
for b in("fafb","banc","male"):
    n=pd.read_feather(f"data/derived/pilot/{b}_nodes.feather"); al=n.alln.to_numpy(); ty=n.type.to_numpy(object); sd=n.side.notna().to_numpy(); ch=json.load(open(f"results/fix-topk/choice_{b}.json"))
    for f,k in dict(removed="removed",flipped="flipped",std="tire_0.5_500",match=ch["dose"]).items():
        A=[]
        for t in inp:
            z=np.load(f"data/derived/topk/runs/{b}__{ch['gain']}__{t}__{k}.npz"); i=z["i"]; A.append(np.sort(z["C"][:,~al[i]&~((ty[i]==t)&sd[i])].sum(1)))
        A=np.array(A)//1000; h=np.histogram(A,[0,1,2,5,10,20,30,40,50,60,70,80,90,100,120])[0]; print(b,f,"trials by kHz bin [0,1,2,5,10,20,30,...,100,120]",h.tolist(),"| inputs with any trial>50k",int((A>50).any(1).sum()),"with mixed trials (min<10k,max>50k)",int(((A.min(1)<10)&(A.max(1)>50)).sum()))
        if b=="male" and f in("std","match","removed"): print({t[4:]:a.tolist() for t,a in zip(inp,A) if a.max()>50})
