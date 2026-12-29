"""Recompute the solvent stress test. Inputs are log contrasts, not raw tables."""
import pandas as pd,numpy as np
from pathlib import Path
root=Path(__file__).resolve().parent
a=pd.read_csv(root/'contrasts.csv')
keys=['idB','idC','doiB','doiC','T']
assert not a.duplicated(keys+['sol']).any()
assert not (set(a.doiB)|set(a.doiC))&set(pd.read_csv(root/'exclude.csv').doi)
assert (a.lo<a.S).all() and (a.S<a.hi).all()
k=a.groupby(keys)
assert (k[['S','lo','hi','method','P']].nunique()==1).all().all()
r=k.agg(S=('S','first'),lo=('lo','first'),hi=('hi','first'),n=('sol','size'),rmin=('r','min'),rmax=('r','max')).reset_index()
assert r.n.min()>=2
def show(label,t):
 print(label,len(t),'pairs',t.groupby(keys[:2]).ngroups,'solutes',len(set(t.idB)|set(t.idC)),'papers',len(set(t.doiB)|set(t.doiC)),'paper pairs',t.groupby(keys[2:4]).ngroups)
show('total',r);print(len(a))
show('nominal',r[(r.rmin<r.S)&(r.rmax>r.S)])
for e in [.1,.2]:
 if e==.2:
  r=a[a.stress20==1].groupby(keys).agg(S=('S','first'),lo=('lo','first'),hi=('hi','first'),n=('sol','size'),rmin=('r','min'),rmax=('r','max')).query('n>=2').reset_index()
  show('20% eligible',r)
 d=np.log((1+e)/(1-e))
 f=(r.rmin+d<r.lo)&(r.rmax-d>r.hi)&(r.hi*r.lo>0)
 w=r[f]
 show('both '+str(e),w)
 show('opposite orders '+str(e),w[(w.rmin+d<0)&(w.rmax-d>0)])
 show('all opposite orders '+str(e),r[(r.rmin+d<0)&(r.rmax-d>0)])
 print('repeat at 2+ temperatures',int((w.groupby(keys[:4]).size()>1).sum()))
 print('largest deletion',max(sum((w.doiB==j)|(w.doiC==j)) for j in set(w.doiB)|set(w.doiC)))
 v=w.groupby(keys[:4]).size().reset_index(name='count').sort_values(['count']+keys[:4],ascending=[False,True,True,True,True])
 seen=set()
 matched=[]
 for row in v.itertuples():
  ids={row.idB,row.idC,row.doiB,row.doiC}
  if not seen&ids:
   seen.update(ids)
   matched.append(row)
 print('greedy disjoint subset',len(matched))
 if e==.1:
  assert len(w)==169 and w.groupby(keys[:2]).ngroups==39
  assert len(a)==55464 and len(r)==10131 and r.groupby(keys[:2]).ngroups==1434
  kept=a.merge(w[keys],on=keys)
  print('switching solvent pairs',sum((x.r<x.lo-d).sum()*(x.r>x.hi+d).sum() for _,x in kept.groupby(keys)))
  for j in ['0c00655','112448','1c00040']:
   t=kept[kept.doiB.str.endswith(j)&(kept['T']==298.15)]
   for _,x in t.groupby('doiC'):
    y=x.loc[[x.r.idxmin(),x.r.idxmax()]]
    print(j,y.doiC.iloc[0],y.sol.str[:14].tolist(),np.round([y.S.iloc[0],y.lo.iloc[0],y.hi.iloc[0],*(y.r-y.S),*(y.r-y.hi-d),*(y.r-y.lo+d)],4))

features=pd.read_csv(root/'features.csv',index_col='id')
def pairs(f):return f.drop_duplicates(['idB','idC'])
for name in features:
 def count(x):
  c=pairs(x)
  return (c.idB.map(features[name])!=c.idC.map(features[name])).sum()
 print(name,count(a),count(kept),count(w))
for x in [a,kept,w]:
 v=pairs(x)
 print("differ on at least one indicator",sum((features.loc[i]!=features.loc[j]).any() for i,j in zip(v.idB,v.idC)))
