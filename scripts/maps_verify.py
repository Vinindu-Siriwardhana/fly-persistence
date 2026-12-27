"""Second, separately written check of the brain-map comparison: pandas on raw label tables, deterministic ties, plus a rank-free
correlation. usage: maps_verify.py smell|taste GAIN|own"""
import sys, json, numpy as np, pandas as pd
kind, gain = sys.argv[1], sys.argv[2]
strict = set(pd.read_csv("results/matched_types_conservative.csv").cell_type)
tab = {}
for b in ("fafb", "banc", "male"):
    n = pd.read_feather(f"data/derived/pilot/{b}_nodes.feather")
    n.loc[~n.type.isin(strict), "type"] = None
    tab[b] = n
local = set().union(*[set(n[n.alln].type.dropna()) for n in tab.values()])
stim = [s for s in json.load(open("data/derived/pilot/stimuli.json")) if s["ok"]]
seen = {"ORN_D", "ORN_DC1", "ORN_DL2d", "ORN_DM1", "ORN_DM5", "ORN_VC1", "ORN_VM2", "ORN_VM7d", "ORN_DA4m"}
inputs = [s["type"] for s in stim if (s["sense"] == "olfactory" and s["type"] not in seen if kind == "smell" else s["sense"] in ("gustatory", "tactile"))]
K = 20 if kind == "smell" else 10


def table(b, t):
    """mean rate per (cell type, side); None if any trial runs away"""
    if kind == "smell":
        g = json.load(open(f"results/fix-topk/choice_{b}.json"))["gain"] if gain == "own" else float(gain)
        z = np.load(f"data/derived/topk/runs/{b}__{g}__{t}__removed.npz")
    else:
        z = np.load(f"data/derived/topk/taste/{b}__{float(gain)}__{t}.npz")
    n = tab[b]
    r = pd.DataFrame(0.0, index=n.index, columns=["rate"])
    r.loc[z["i"], "rate"] = z["C"].mean(0)
    keep = (n.type != t) & ~n.alln
    tot = z["C"][:, keep.to_numpy()[z["i"]]].sum(1).max()
    if tot > 1e5:
        return None
    d = n[keep & n.type.notna()].assign(rate=r.rate)
    d = d[~d.type.isin(local)]
    return d.groupby("type").rate.mean(), d[d.side == "left"].groupby("type").rate.mean(), d[d.side == "right"].groupby("type").rate.mean()


def share(u, v):
    if min((u >= 5).sum(), (v >= 5).sum()) < K:
        return np.nan, np.nan
    top = lambda s: set(s.sort_index().sort_values(ascending=False, kind="stable").index[:K])
    j = pd.concat([u, v], axis=1).fillna(0)
    j = np.log1p(j[(j >= 5).any(axis=1)])
    return len(top(u) & top(v)) / K, j.iloc[:, 0].corr(j.iloc[:, 1])


rows = []
for t in inputs:
    R = {b: table(b, t) for b in tab}
    for b in tab:
        if R[b]:
            rows.append((t, "other side", *share(R[b][1], R[b][2])))
    for a, b in (("fafb", "banc"), ("fafb", "male"), ("banc", "male")):
        if R[a] and R[b]:
            rows.append((t, "other map", *share(R[a][0], R[b][0])))
d = pd.DataFrame(rows, columns=["type", "what", "shared", "corr"]).dropna()
q = d.groupby(["type", "what"])[["shared", "corr"]].mean().unstack().dropna()
print(kind, gain, "inputs", len(q), "\n", q.mean().round(2).to_string(), "\nmap lower than side in", int((q[("shared", "other map")] < q[("shared", "other side")]).sum()))
