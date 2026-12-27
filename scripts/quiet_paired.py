"""Paired uncertainty for the drop between all trials and quiet trials (per input, resampled across inputs)."""
import numpy as np,pandas as pd
d=pd.read_csv("results/fix-topk-v2/quiet.csv").dropna(); x=(d["all"]-d.quiet).to_numpy(); r=np.random.default_rng(1)
def ci(v): b=v[r.integers(0,len(v),(100000,len(v)))].mean(1); return "%.3f [%.3f, %.3f]"%(v.mean(),*np.percentile(b,[2.5,97.5]))
print("inputs",len(x),"| mean drop",ci(x),"| median drop %.3f"%np.median(x),"| lower with quiet trials in",int((x>0).sum()),"| drop above 0.10 in",int((x>.1).sum()))
print("leave one input out: mean drop from %.3f to %.3f"%(min((x.sum()-x)/(len(x)-1)),max((x.sum()-x)/(len(x)-1)))); s=np.sort(x)[::-1]; print("without the four largest: %.3f"%s[4:].mean())
