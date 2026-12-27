"""How long does activity last after input stops? Male 1.4, standard depression, input off for 2 s. usage: v2_duration.py PART"""
import sys; ARG=int(sys.argv[1]); sys.argv=["v2.py","none","male"]; exec(open("scripts/v2.py").read().split('if part=="cal":')[0])
TOT2=30500
for t in ("ORN_DL5","ORN_VA4","ORN_VM3","ORN_DA2","ORN_VC2","ORN_VM7v")[ARG::3]:
    G,hz=m.stim(t); st=np.concatenate(G); tag=f"dur_{t}"; i,o=V+tag+".txt",V+tag+".tmp"
    with open(i,"w") as h: h.write(f"trials 5 steps {TOT2}\n"+"".join(f"P {q} {r}\n" for a,r in zip(G,hz) for q in a)+m.fix("tire_0.5_500")+f"O {ON}\n")
    subprocess.run([os.path.abspath("bin/lif.exe"),f"{O}male_1_raw_inh.bin",i,o,"4",str(int.from_bytes(hashlib.md5(tag.encode()).digest()[:4],"little")),str(.275*1.4)],check=True); x=np.fromfile(o,np.int32).reshape(-1,3); os.remove(i); os.remove(o)
    ok=~m.al.copy(); ok[st]=False; x=x[ok[x[:,2]]]
    for k in range(5): y=x[x[:,0]==k,1]; print(t,k,"spikes/s in 100 ms windows ending 0,.3,.5,1,1.5,2 s after input:",[int(((y>=ON+e-1000)&(y<ON+e)).sum()*10) for e in (0,3000,5000,10000,15000,20000)],flush=True)
