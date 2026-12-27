import sys; sys.path.insert(0,"results/audit")
from a3_maps import *
def get(b,gn,t,f): k=f"{gn}|{t}|{f}"; return rates(b,k,al,None) if (b,k) in D and W[b,k]<=1e5 else None
def msk(t): m=base.copy(); m[ix[t]]=False; return m
cfg=[("fafb","1.0","fafb","1.4"),("male","1.0","male","1.4"),("banc","0.7","banc","1.0"),("fafb","1.4","male","1.4"),("fafb","1.0","male","1.4"),("fafb","1.0","male","1.0"),("fafb","1.4","male","1.0"),("fafb","1.4","banc","0.7"),("fafb","1.0","banc","0.7"),("male","1.4","banc","0.7"),("male","1.0","banc","0.7")]
rows=[]
for K in(10,20):
  for a,ga,b,gb in cfg:
    for t in SM:
      for f in F:
        u,v=get(a,ga,t,f),get(b,gb,t,f)
        if u is None or v is None: continue
        m=msk(t); s=share(u,v,K,m); rows.append((K,f"{a}{ga}-{b}{gb}",t,f,s,(u[m]>=5).sum(),(v[m]>=5).sum()))
d=pd.DataFrame(rows,columns="K cmp type fix sh nu nv".split()).dropna(); q=d.groupby(["K","cmp","type"])[["sh","nu","nv"]].mean().reset_index(); print(q.groupby(["K","cmp"]).agg(inputs=("sh","size"),share=("sh","mean"),nu=("nu","median"),nv=("nv","median")).round(2).to_string())
x=d[(d["cmp"]=="fafb1.4-male1.4")&(d.K==20)].copy(); x["lr"]=np.abs(np.log(x.nu/x.nv)); print("fafb1.4-male1.4 corr(share,|log responder ratio|) spearman",round(x.sh.rank().corr(x.lr.rank()),2)); print(x.groupby(pd.cut(x.lr,[0,.5,1,2,5])).sh.agg(["size","mean"]).round(2))
# taste
rows=[]
for K in(10,20):
  for a,ga,b,gb in [("fafb","1.0","fafb","1.4"),("male","1.0","male","1.4"),("fafb","1.0","male","1.0"),("fafb","1.0","male","1.4"),("fafb","1.4","male","1.4"),("fafb","1.0","banc","1.0"),("male","1.0","banc","1.0"),("male","1.4","banc","1.0")]:
    for t in TT:
        u,v=get(a,ga,t,"taste"),get(b,gb,t,"taste")
        if u is None or v is None: continue
        rows.append((K,f"{a}{ga}-{b}{gb}",t,share(u,v,K,msk(t)),(u[msk(t)]>=5).sum(),(v[msk(t)]>=5).sum()))
d=pd.DataFrame(rows,columns="K cmp type sh nu nv".split()).dropna(); print("TASTE");print(d.groupby(["K","cmp"]).agg(inputs=("sh","size"),share=("sh","mean"),nu=("nu","median"),nv=("nv","median")).round(2).to_string())
