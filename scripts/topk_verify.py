"""Second, separately written check of the primary comparison. Shares no analysis code with topk_analyse.py.
Rebuilds stimulated cells and local neurons from the raw annotation tables, re-derives overlap with fixed (not random) halves,
and adds a rank-free measure: Pearson correlation of log rates. usage: topk_verify.py main|common"""
import sys, json, glob, numpy as np, pandas as pd
part = sys.argv[1]
types = json.load(open("data/derived/pilot/stimuli.json"))
seen = {"ORN_D", "ORN_DC1", "ORN_DL2d", "ORN_DM1", "ORN_DM5", "ORN_VC1", "ORN_VM2", "ORN_VM7d", "ORN_DA4m"}
new = [s["type"] for s in types if s["ok"] and s["sense"] == "olfactory" and s["type"] not in seen]
assert len(new) == 28

ids = pd.read_csv("external/Drosophila_brain_model/Completeness_783.csv", index_col=0).index
f = pd.read_feather("data/raw/fafb_783/meta.feather")
f["k"] = f.fafb_783_id.astype("int64")
f = f.drop_duplicates("k").set_index("k").reindex(ids)
b = pd.read_feather("data/derived/banc_nodes.feather")
m = pd.read_feather("data/derived/male_nodes.feather")
tables = {
    "fafb": (f.cell_type.to_numpy(object), (f.cell_class == "antennal_lobe_local_neuron").to_numpy()),
    "banc": (b.cell_type.to_numpy(object), b.cell_class.fillna("").str.contains("antennal_lobe_local").to_numpy()),
    "male": (m.type.to_numpy(object), (m["class"] == "ALLN").to_numpy()),
}


def load(mp, gain, t, fix):
    z = np.load(f"data/derived/topk/runs/{mp}__{gain}__{t}__{fix}.npz")
    label, local = tables[mp]
    keep = np.array([(label[i] != t) and not local[i] for i in z["i"]])
    return z["i"][keep], z["C"][:, keep].astype(float)


def best20(cells, counts):
    s = pd.Series(counts.sum(0), index=cells)
    # deterministic tie-break by cell index: independent of the random one used in the main analysis
    return set(s.sort_index().sort_values(ascending=False, kind="stable").index[:20])


out = []
for mp in tables:
    ch = json.load(open(f"results/fix-topk/choice_{mp}.json"))
    gain = ch["gain"] if part == "main" else 1.0
    for t in new:
        ia, A = load(mp, gain, t, "removed")
        ib, B = load(mp, gain, t, ch["dose"])
        peak = max(A.sum(1).max(), B.sum(1).max())
        nmin = min((A.mean(0) >= 5).sum(), (B.mean(0) >= 5).sum())
        odd, even = slice(0, None, 2), slice(1, None, 2)
        a1, a2, b1, b2 = best20(ia, A[odd]), best20(ia, A[even]), best20(ib, B[odd]), best20(ib, B[even])
        o = lambda x, y: len(x & y) / 20
        u = np.union1d(ia, ib)
        v = lambda i, X: np.log1p(pd.Series(X.mean(0), index=i).reindex(u, fill_value=0).to_numpy())
        va, vb = v(ia, A), v(ib, B)
        act = (va >= np.log1p(5)) | (vb >= np.log1p(5))
        out.append(dict(map=mp, type=t, ok=bool(nmin >= 20 and peak <= 1e5), within=(o(a1, a2) + o(b1, b2)) / 2,
                        between=np.mean([o(a1, b1), o(a1, b2), o(a2, b1), o(a2, b2)]),
                        corr=np.corrcoef(va[act], vb[act])[0, 1] if act.sum() > 5 else np.nan))
r = pd.DataFrame(out)
common = r.groupby("type").ok.all()
common = common.index[common]
r["excess"] = r.within - r.between
print("countable per map", r.groupby("map").ok.sum().to_dict(), "| all three", len(common))
print("primary inputs:\n", r[r.type.isin(common)].groupby("map")[["within", "between", "excess", "corr"]].mean().round(3).to_string())
print("all countable per map:\n", r[r.ok].groupby("map")[["within", "between", "excess", "corr"]].mean().round(3).to_string())
r.to_csv(f"results/fix-topk/verify_{part}.csv", index=False)
