import os,subprocess,json,hashlib,time,numpy as np,pandas as pd
O="data/derived/pilot/"; D="data/derived/topk/"; DS=["fafb","banc","male"]; SEEN=["ORN_D","ORN_DC1","ORN_DL2d","ORN_DM1","ORN_DM5","ORN_VC1","ORN_VM2","ORN_VM7d"]
ST={s["type"]:s for s in json.load(open(O+"stimuli.json")) if s["ok"] and s["sense"]=="olfactory"}; NEW=sorted(set(ST)-set(SEEN)-{"ORN_DA4m"})
class Map:
    def __init__(s,b):
        s.b=b; s.n=pd.read_feather(O+b+"_nodes.feather"); s.N=len(s.n); s.al=s.n.alln.to_numpy(); s.X=np.flatnonzero(s.n.alln&s.n.exc)
    def fix(s,f):
        if f=="none": return ""
        if f=="removed": return "".join(f"W {i} 0\n" for i in s.X)
        if f=="flipped": return "".join(f"W {i} -1\n" for i in s.X)
        u,t=f.split("_")[1:]; return "".join(f"E {i} {u} {t}\n" for i in s.X)   # tire_U_tau
    def stim(s,t):
        k=DS.index(s.b)*2; g=[np.flatnonzero((s.n.type==t)&(s.n.side==q)) for q in ("left","right")]; return g,ST[t]["rates"][k:k+2]
    def run(s,t,f,trials,steps,threads,salt="",gain=1.):
        """counts [trials x cells] after the first 50 ms; steps in 0.1 ms"""
        g,hz=s.stim(t); tag=f"{s.b}__{t}__{f}__{gain}{salt}"; i,o=D+tag+".txt",D+tag+".tmp"; seed=int.from_bytes(hashlib.md5(tag.encode()).digest()[:4],"little")
        with open(i,"w") as h: h.write(f"trials {trials} steps {steps}\n"+"".join(f"P {q} {r}\n" for a,r in zip(g,hz) for q in a)+s.fix(f))
        subprocess.run([os.path.abspath("bin/lif.exe"),f"{O}{s.b}_1_raw_inh.bin",i,o,str(threads),str(seed),str(.275*gain)],check=True); x=np.fromfile(o,np.int32).reshape(-1,3); os.remove(i); os.remove(o); x=x[x[:,1]>=500]
        return np.bincount(x[:,0].astype(np.int64)*s.N+x[:,2],minlength=trials*s.N).reshape(trials,s.N).astype(np.uint16)
