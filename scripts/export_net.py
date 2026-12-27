import sys,numpy as np,pandas as pd
comp,con,out=sys.argv[1:4]; N=len(pd.read_csv(comp,index_col=0))
c=pd.read_parquet(con,columns=["Presynaptic_Index","Postsynaptic_Index","Excitatory x Connectivity"])
p=c.iloc[:,0].to_numpy(); o=np.argsort(p,kind="stable")
with open(out,"wb") as f:
    np.array([N,len(c)],np.int64).tofile(f); np.concatenate([[0],np.cumsum(np.bincount(p,minlength=N))]).astype(np.int64).tofile(f)
    c.iloc[:,1].to_numpy()[o].astype(np.int32).tofile(f); c.iloc[:,2].to_numpy()[o].astype(np.float32).tofile(f)
print(out,N,len(c))
