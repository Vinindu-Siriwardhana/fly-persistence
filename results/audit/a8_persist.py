"""Few short runs: does activity outlast the input in 'non-runaway' conditions? Input on 0-300 ms, off 300-600 ms."""
import numpy as np,pandas as pd,json,subprocess,os,time
B=("fafb","banc","male"); S={s["type"]:s for s in json.load(open("data/derived/pilot/stimuli.json"))}
for b,gn,t,f,nt in(("male",1.4,"ORN_DA2","std",4),("male",1.4,"ORN_VA2","std",3),("male",1.4,"ORN_VC2","match",4),("male",1.4,"ORN_DP1m","flipped",2),("fafb",1.4,"ORN_VC5","std",2),("fafb",1.4,"ORN_DM2","removed",2),("male",1.0,"ORN_DA2","std",2)):
    n=pd.read_feather(f"data/derived/pilot/{b}_nodes.feather"); X=np.flatnonzero(n.alln&n.exc); r=S[t]["rates"]; k=2*B.index(b); L=[f"trials {nt} steps 6000","O 3000"]; st=[]
    for q,s in enumerate(("left","right")):
        c=np.flatnonzero((n.type==t)&(n.side==s)); st+=list(c); L+=[f"P {i} {r[k+q]}" for i in c]
    dose={"std":(.5,500),"match":(.95,2000)}
    L+=[f"W {i} 0" if f=="removed" else f"W {i} -1" if f=="flipped" else f"E {i} {dose[f][0]} {dose[f][1]}" for i in X]
    p="results/audit/sim_in.txt"; o="results/audit/sim_out.bin"; open(p,"w").write("\n".join(L)+"\n"); t0=time.time()
    subprocess.run([os.path.abspath("bin/lif.exe"),f"data/derived/pilot/{b}_1_raw_inh.bin",p,o,"1","4242",str(.275*gn)],check=True); x=np.fromfile(o,np.int32).reshape(-1,3); os.remove(p); os.remove(o); al=n.alln.to_numpy(); x=x[~al[x[:,2]]&~np.isin(x[:,2],st)]
    w=[[int(((x[:,0]==q)&(x[:,1]>=a)&(x[:,1]<a+500)).sum()*20) for a in(2500,3500,4500,5500)] for q in range(nt)]; print(b,gn,t,f,"spikes/s at 250-300 (input on) | 350-400,450-500,550-600 (off):",w,round(time.time()-t0),"s",flush=True)
