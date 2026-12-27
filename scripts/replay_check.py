"""Replay the stored input-neuron spikes from the authors' trials; compare every other neuron's spikes exactly."""
import os,sys,subprocess,numpy as np,pandas as pd
sys.path.insert(0,"scripts"); from sugar import SUGAR
R="external/Drosophila_brain_model/"; ids=pd.read_csv(R+"2023_03_23_completeness_630_final.csv",index_col=0).index
ix={j:i for i,j in enumerate(ids)}; sg=[ix[s] for s in SUGAR]
for name,sil in [("sugarR_100Hz",None),("sugarR",None),("sugarR-720575940621754367",720575940621754367)]:
    d=pd.read_parquet(R+f"results/example/{name}.parquet"); nt=d.trial.nunique()
    d["s"]=np.rint(d.t.astype(float)*1e4).astype(int); d["n"]=d.flywire_id.map(ix)
    fz=d[d.n.isin(sg)].sort_values(["trial","s"])
    inp=f"data/derived/replay_{name}.txt"
    with open(inp,"w") as f:
        f.write(f"trials {nt} steps 10000\n"); 
        if sil: f.write(f"S {ix[sil]}\n")
        f.writelines(f"F {a} {b} {c}\n" for a,b,c in fz[["trial","s","n"]].itertuples(index=False))
    o=f"data/derived/replay_{name}.bin"; subprocess.run([os.path.abspath("bin/lif.exe"),"data/derived/net630.bin",inp,o,"6","0","0.275"],check=True)
    m=np.fromfile(o,np.int32).reshape(-1,3); m=m[~np.isin(m[:,2],sg)]
    a=set(map(tuple,d[~d.n.isin(sg)][["trial","s","n"]].to_numpy().tolist())); b=set(map(tuple,m.tolist()))
    print(name,"| input rate Hz",round(len(fz)/nt/21,1),"| authors",len(a),"ours",len(b),"identical",len(a&b),f"= {len(a&b)/len(a|b):.4%}")
    k=ix[720575940660219265]; print("   MN9 authors",sum(x[2]==k for x in a)/nt,"ours",sum(x[2]==k for x in b)/nt)
