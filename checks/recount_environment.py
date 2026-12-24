"""The main numbers of the environmental maps once more from the saved errors, sharing no code with uses.py: plain means over countries.
python checks/recount_environment.py      (from the repository, after environment/forest.py)"""
import pickle, glob, numpy as np, pandas as pd
rows=[]
for f in sorted(glob.glob("environment/data/waves/*.pkl")):
    e=pickle.load(open(f,"rb")); n=e["new"]; far=e["far"]
    for m in ("forest","kriged"):
        r=dict(c=e["net"][:2],m=m,n=len(far),k=int(far.sum()),real=n[m].mean(),far=n[m][far].mean() if far.any() else np.nan)
        for t,q in e["folds"].items(): r[t]=q[m].mean()
        rows.append(r)
D=pd.DataFrame(rows); out=[]
for (m,c),q in D.groupby(["m","c"]):
    N=q.n.sum(); w=lambda x,k: np.average(q[x].where(q[k]>0),weights=q[k]) if (q[k]>0).all() else (q[x][q[k]>0]*q[k][q[k]>0]).sum()/q[k][q[k]>0].sum()
    out.append(dict(m=m,c=c,n=N,k=q.k.sum(),**{t:np.log(w(t,"n")/w("real","n")) for t in ("random","matching","blocks","environment")},**({f"{t}, remote":np.log(w(t,"k")/w("far","k")) for t in ("random","blocks","environment")} if q.k.sum()>=20 else {})))
O=pd.DataFrame(out); pct=lambda v:100*np.expm1(v)
print(pct(O.drop(columns=["c","n","k"]).groupby("m").mean()).round(1).T.to_string()); print(O.groupby("m").size())
G=O[O.m=="forest"].set_index("c"); print((pct(G[["random","blocks","environment"]])).round(0).assign(n=G.n).T.to_string())
