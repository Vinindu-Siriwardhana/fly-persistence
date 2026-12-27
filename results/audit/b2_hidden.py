"""Seeds, and a few short runs: is there persistence hidden in the excluded local neurons / stimulated cells? input 0-300 ms, read 500-600 ms"""
import numpy as np,pandas as pd,json,subprocess,os,glob,hashlib
fs=[os.path.basename(f)[:-4].split("__") for f in glob.glob("data/derived/topk/v2/*.npz")]; tg=[f"v2_{'test' if t.startswith('ORN') else 'taste'}_{b}_{t}_{f}_{g}" for b,g,t,f in fs]; h=[hashlib.md5(x.encode()).digest()[:4] for x in tg]; print("seeds",len(h),len(set(h)))
B=("fafb","banc","male"); S={s["type"]:s for s in json.load(open("data/derived/pilot/stimuli.json"))}
for b,g,t,U in(("fafb",.7,"ORN_DL5",(.8,2000)),("fafb",.7,"ORN_VM6v",(.8,2000)),("banc",.6,"ORN_DM2",(.8,500)),("banc",.6,"ORN_VA4",(.8,500)),("male",1.2,"ORN_DM2",(.95,2000)),("male",1.2,"ORN_VA2",(.95,2000))):
    n=pd.read_feather(f"data/derived/pilot/{b}_nodes.feather"); al=n.alln.to_numpy(); X=np.flatnonzero(n.alln&n.exc); k=2*B.index(b); L=["trials 3 steps 6000","O 3000"]; st=[]
    for q,s in enumerate(("left","right")):
        c=np.flatnonzero((n.type==t)&(n.side==s)); st+=list(c); L+=[f"P {i} {S[t]['rates'][k+q]}" for i in c]
    L+=[f"E {i} {U[0]} {U[1]}" for i in X]; p,o="results/audit/s.txt","results/audit/s.bin"; open(p,"w").write("\n".join(L)+"\n"); subprocess.run([os.path.abspath("bin/lif.exe"),f"data/derived/pilot/{b}_1_raw_inh.bin",p,o,"1","777",str(.275*g)],check=True); x=np.fromfile(o,np.int32).reshape(-1,3); os.remove(p); os.remove(o); y=x[x[:,1]>=5000]; print(b,g,t,"late local-neuron spikes/s",al[y[:,2]].sum()*10/3,"stimulated",np.isin(y[:,2],st).sum()*10/3,"other",(~al[y[:,2]]&~np.isin(y[:,2],st)).sum()*10/3,flush=True)
