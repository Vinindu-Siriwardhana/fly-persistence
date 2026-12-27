"""Count cell types matched across male CNS v1.0, FAFB v783 and BANC v888, both hemispheres.
Anchor vocabulary: FAFB cell_type. Usage: python match_types.py RAW_DIR OUT_CSV"""
import sys, pandas as pd, numpy as np
raw,out=sys.argv[1:3]
F=pd.read_feather(f"{raw}/fafb_783/meta.feather")
B=pd.read_feather(f"{raw}/banc_888/meta.feather")
M=pd.read_feather(f"{raw}/malecns_v1.0/annotations.feather")
F=F[F.cell_type.notna()&~F.super_class.isin(["glia"])&F.side.isin(["left","right"])&~F.status.fillna("").str.contains("not_a_neuron|duplicate")]
B=B[(B.super_class!="glia")&~B.status.fillna("").str.contains("GLIA|NOT_A_NEURON|TOO_SMALL|DUPLICATE")].copy()
M=M[M.superclass.notna()&(M.status=="Traced")].copy()
suffix=M.instance.str.extract(r"_([LR])$")[0]
M["side"]=M.somaSide.where(M.somaSide.isin(["L","R"])).fillna(M.rootSide.where(M.rootSide.isin(["L","R"]))).fillna(suffix).map({"L":"left","R":"right"})
print("rows F,B,M",len(F),len(B),len(M),"| male without side",M.side.isna().sum())
anchors=set(F.cell_type)
# label provenance
for c in ["fafb_cell_type","malecns_cell_type","manc_cell_type"]:
    s=B[c].dropna(); print(c,"auto fraction",round(s.str.startswith("auto:").mean(),3),"n",len(s))
print("BANC cell_type starting auto:",B.cell_type.fillna("").str.startswith("auto:").sum(),
      "| in FAFB vocab",round(B.cell_type.dropna().isin(anchors).mean(),3))
def counts(d,col,name):
    t=d[d[col].notna()&d.side.notna()].groupby([col,"side"]).size().unstack(fill_value=0).reindex(columns=["left","right"],fill_value=0)
    return t.rename(columns={"left":name+"_L","right":name+"_R"})
T=counts(F,"cell_type","F")
T["super_class"]=F.groupby("cell_type").super_class.agg(lambda s:s.value_counts().index[0])
# male -> FAFB: any = exploded lists; single = unambiguous
# flywireType holds some outdated FAFB names (e.g. MN9 -> CB0701), so prefer the male type name when it is a current FAFB name
m=M[M.flywireType.notna()|M.type.isin(anchors)].copy()
fw1=m.flywireType.where(~m.flywireType.fillna(",").str.contains(","))
c=m[m.type.isin(anchors)&fw1.isin(anchors)]
print("male: both labels are current FAFB names n",len(c),"disagree",int((c.type!=c.flywireType).sum()))
m["one"]=m.type.where(m.type.isin(anchors)).fillna(fw1)
m["flywireType"]=m.one.fillna(m.flywireType)
ex=m.assign(a=m.flywireType.str.split(",")).explode("a"); ex["a"]=ex.a.str.strip()
T=T.join(counts(ex,"a","Mall")).join(counts(m,"one","M"))
r=m[m.one.notna()].groupby("one").type.nunique(); T["male_types_per_anchor"]=r
fw=m.groupby("type").flywireType.nunique(); bad=set(m[m.type.map(fw)>1].one.dropna()); T["male_type_split"]=T.index.isin(bad)
# BANC -> FAFB
strip=lambda s:s.str.replace("^auto:","",regex=True)
B["any"]=B.cell_type.where(B.cell_type.isin(anchors)).fillna(strip(B.fafb_cell_type)).fillna(B.fafb_alignment_cell_type)
B["named"]=B.cell_type.where(B.cell_type.isin(anchors))
ft=F.set_index("fafb_783_id").cell_type
B["mt"]=B.fafb_match.map(ft)
manual=B.fafb_cell_type.where(~B.fafb_cell_type.fillna("").str.startswith("auto:"))
B["strict"]=B.named.where((B.proofread=="TRUE")&((manual==B.named)|(B.mt==B.named)))
h=B[B.named.notna()&B.mt.notna()]; print("named label vs type of its matched FAFB neuron: agree",round((h.named==h.mt).mean(),3),"n",len(h))
for c,n in [("any","Bany"),("named","Bnam"),("strict","Bstr")]: T=T.join(counts(B,c,n))
T=T.fillna({c:0 for c in T.columns if c[-2:] in("_L","_R")})
both=lambda n:(T[n+"_L"]>0)&(T[n+"_R"]>0)
T["t0_FAFB_bilateral"]=both("F")
T["t1_loose"]=T.t0_FAFB_bilateral&both("Mall")&both("Bany")
T["t2_named"]=T.t0_FAFB_bilateral&both("M")&both("Bnam")
T["t3_strict"]=T.t0_FAFB_bilateral&both("M")&both("Bstr")&(T.male_types_per_anchor==1)&~T.male_type_split
# t4: cell counts also agree within 2x across all six dataset-sides; uses named BANC count, strict evidence retained
six=T[["F_L","F_R","M_L","M_R","Bnam_L","Bnam_R"]]
T["t4_count_ok"]=T.t3_strict&(six.max(axis=1)<=2*six.min(axis=1))
T["t5_single_pair"]=T.t4_count_ok&(six.max(axis=1)==1)
tiers=[c for c in T if c[:2] in("t0","t1","t2","t3","t4","t5")]
print("\nTYPES"); g=T.groupby("super_class")[tiers].sum(); g.loc["TOTAL"]=g.sum()
no=T[~T.super_class.str.contains("optic_lobe|visual")]; g.loc["TOTAL excl. optic/visual"]=no[tiers].sum(); print(g.to_string())
n=T.F_L+T.F_R; print("\nFAFB NEURON COVERAGE (fraction of typed, sided neurons)")
print(pd.DataFrame({"all":[n[T[t]].sum()/n.sum() for t in tiers],"excl_optic_visual":[n[no.index][no[t]].sum()/n[no.index].sum() for t in tiers]},index=tiers).round(3).to_string())
S=T[T.t0_FAFB_bilateral&~T.super_class.str.contains("optic_lobe|visual")]
print("\nWHY non-visual bilateral types fail strict:",dict(no_male=int((~(both("M").loc[S.index])).sum()),no_BANC_named=int((~both("Bnam").loc[S.index]).sum()),named_not_strict=int((both("Bnam")&~both("Bstr")).loc[S.index].sum()),male_not_1to1=int(((S.male_types_per_anchor>1)|S.male_type_split).sum())))
print("\nlandmarks"); k=[x for x in T.index if x in("DNp01","DNg100","LC4","LPLC2","MN9","aBN1","DNa02","EPG","MBON05","DNp09") or "GRN" in x or x.startswith("LB")]
print(T.loc[k,["super_class","F_L","F_R","M_L","M_R","Bnam_L","Bnam_R","Bstr_L","Bstr_R"]+tiers[2:5]].head(30).to_string())
T.to_csv(out)
