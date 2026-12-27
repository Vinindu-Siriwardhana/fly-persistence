"""Firing rate over time for the 30 trials of v2_duration.py, replayed with the same random numbers. usage: v2_timecourse.py run PART(0-2) | check"""
import sys; ARG=sys.argv[1:]; sys.argv=["v2.py","none","male"]; exec(open("scripts/v2.py").read().split('if part=="cal":')[0])
TOT2,BIN=30500,200; T6=("ORN_DL5","ORN_VA4","ORN_VM3","ORN_DA2","ORN_VC2","ORN_VM7v"); fn=lambda k:OUT+f"timecourse_{k}.csv"
if ARG[0]=="run":
    rows=[]
    for t in T6[int(ARG[1])::3]:
        G,hz=m.stim(t); st=np.concatenate(G); tag=f"dur_{t}"; i,o=V+"tc_"+tag+".txt",V+"tc_"+tag+".tmp"
        with open(i,"w") as h: h.write(f"trials 5 steps {TOT2}\n"+"".join(f"P {q} {r}\n" for a,r in zip(G,hz) for q in a)+m.fix("tire_0.5_500")+f"O {ON}\n")
        subprocess.run([os.path.abspath("bin/lif.exe"),f"{O}male_1_raw_inh.bin",i,o,"4",str(int.from_bytes(hashlib.md5(tag.encode()).digest()[:4],"little")),str(.275*1.4)],check=True); x=np.fromfile(o,np.int32).reshape(-1,3); os.remove(i); os.remove(o)
        ok=~m.al.copy(); ok[st]=False; x=x[ok[x[:,2]]]
        for k in range(5):
            y=x[x[:,0]==k,1]; n=np.bincount(y//100,minlength=TOT2//100); late=int(((y>=ON+2000)&(y<ON+3000)).sum()*10)
            rows+=[(t,k,late,10*j,int(c)) for j,c in enumerate(n)]
    pd.DataFrame(rows,columns="type trial late ms spikes".split()).to_csv(fn(ARG[1]),index=False)   # spikes per 10 ms
else:
    import re; d=pd.concat(pd.read_csv(fn(k)) for k in range(3)); bad=n=0
    for k in range(3):
        for l in open(OUT+f"duration_{k}.txt"):
            t,q=l.split()[:2]; want=eval(l[l.rindex("["):]); g=d[(d.type==t)&(d.trial==int(q))].set_index("ms").spikes
            got=[int(g.loc[1050+e-100:1050+e-10].sum()*10) for e in (0,300,500,1000,1500,2000)]; n+=6; bad+=sum(a!=b for a,b in zip(want,got))
    print("windows compared",n,"different",bad); z=d.drop_duplicates(["type","trial"]); print("trials",len(z),"above limit",int((z.late>LIM).sum()))
