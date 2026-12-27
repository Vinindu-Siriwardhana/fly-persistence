"""Download the source data and check it against the files used in the paper (about 1.7 GB). usage: get_data.py [fafb]
With 'fafb', only the FlyWire files needed to rebuild its node table."""
import hashlib,os,sys,urllib.request
G="https://storage.googleapis.com/"; M=G+"flyem-male-cns/v1.0/connectome-data/flat-connectome/"; L=G+"lee-lab_brain-and-nerve-cord-fly-connectome/compiled_data/"; S="https://raw.githubusercontent.com/philshiu/Drosophila_brain_model/91bdd1e7dcf193f3e7ca5a8933497fcef63b7960/"
FILES=[("external/Drosophila_brain_model/Completeness_783.csv",S+"Completeness_783.csv","52b0ac6094cd32c546f8d4c341e094376f48f4e791f8db9b166de5dff8199ea4"),
("external/Drosophila_brain_model/Connectivity_783.parquet",S+"Connectivity_783.parquet","efeb23fb99098e9c390f6869969b2a121a2ee92c833cfc45ecb2c1d8e1af0347"),
("data/raw/fafb_783/meta.feather",L+"fafb_783/fafb_783_meta.feather","5e248762d5308bf31e77b0ec5a6acd91ad11a22213b8cd985229c5917acd1823"),
("data/raw/banc_888/meta.feather",L+"banc_888/banc_888_meta.feather","60a7c2252841c9f05aef0803c84bc3be7802b211f6bd2a40cef123ee3ad6265f"),
("data/raw/malecns_v1.0/annotations.feather",M+"body-annotations-male-cns-v1.0-minconf-0.5.feather","2177e246113e4cfbf1e7772ec37c6da1955ff22e8063d0b1f833101f99a9a3b2"),
("data/raw/malecns_v1.0/nt.feather",M+"body-neurotransmitters-male-cns-v1.0.feather","95c9289220663abeb3409f3ad9e5a7f8a53f8093f5139d15502cd08da8879621"),
("data/raw/banc_888/edgelist_v3.feather",L+"banc_888/banc_888_edgelist_simple_v3.feather","8c296e946f3c69a8c7222f30ad75fa8a98eeb189124fec6df829c9125f4be64b"),
("data/raw/malecns_v1.0/weights.feather",M+"connectome-weights-male-cns-v1.0-minconf-0.5.feather","e35da783d1c686b2b58b3b87cd6a403ae43bfcfba8bff28e08ef752c1a56afc1")]
def digest(p):
    h=hashlib.sha256()
    with open(p,"rb") as f:
        while b:=f.read(1<<22): h.update(b)
    return h.hexdigest()
bad=0
for p,u,want in (FILES[:3] if "fafb" in sys.argv else FILES):
    if not (os.path.exists(p) and digest(p)==want):
        os.makedirs(os.path.dirname(p),exist_ok=True); print("downloading",p,flush=True); urllib.request.urlretrieve(u,p+".part"); os.replace(p+".part",p)
    ok=digest(p)==want; bad+=not ok; print("ok " if ok else "CHANGED SINCE THE PAPER",p,flush=True)
sys.exit(bad>0)
