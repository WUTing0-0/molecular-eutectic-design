"""Reproduce the Figure 4D sign thresholds and the same-solvent recurrence test.
Run after the checks listed in README.md, from the root of the supplementary files.
Only the 55,464 archived log contrasts are required. No new model fits or measurements.
"""
from pathlib import Path
import numpy as np,pandas as pd,sys,itertools
root=Path(sys.argv[1] if len(sys.argv)>1 else '.')
v=pd.read_csv(root/'p315/representatives.csv')
assert len(v)==78 and np.all(v.dL*v.r<0)
assert np.allclose(v.r,v.S+v.q,atol=1e-10,rtol=0)
assert ((v.r/v.S>0)&(v.r/v.S<1)).sum()==53
assert (v.S*v.q<0).sum()==61 and (v.S*v.q>0).sum()==17
u=pd.read_csv(root/'p315/matched.csv')
a=u.pivot(index=['id','temp'],columns='model',values='class4')
b=u.pivot(index=['id','temp'],columns='model',values='class_obs')
assert a.shape==b.shape==(38,3)
good=((a.abs()==1)&(b.abs()==1)).all(axis=1)
assert good.sum()==37 and (a.eq(b).all(axis=1)&good).sum()==6
print('Boundary orientation and attribution checks passed')
x=pd.read_csv(root/'p310/contrasts.csv')
K=['idB','idC','doiB','doiC','T']
assert len(x)==55464 and not x.duplicated(K+['sol']).any()
assert x.groupby(K).ngroups==10131 and x.groupby(K[:2]).ngroups==1434
assert (x.groupby(K)[['P','S','lo','hi']].nunique()==1).all().all()
for e in [.1,.2]:
 a=x if e==.1 else x[x.stress20.eq(1)]
 d=np.log((1+e)/(1-e))
 groups=[];rec=[]
 for k,g in a.groupby(K):
  if len(g)<2: continue
  l,h,s=g.iloc[0][['lo','hi','S']]
  # Explicit interval subtraction, tested without selecting a regression slope.
  if l<=0<=h:continue
  k1=g.r.to_numpy()-d-h
  k2=g.r.to_numpy()+d-l
  plus=(k1>1.e-9);minus=(k2 < -1.e-9)
  if not (plus.any() and minus.any()):continue
  r=g.r.to_numpy()
  preserve=(np.sign(s)*r>d+1.e-9).all()
  groups.append([*k,preserve])
  if preserve:
   for i,j in itertools.product(g.sol[plus],g.sol[minus]):
    rec.append([*k,i,j])
 u=pd.DataFrame(groups,columns=K+['hold'])
 y=u[u.hold]
 w=pd.DataFrame(rec,columns=K+['positive','negative'])
 rec=w.groupby(K[:4]+['positive','negative'])['T'].nunique().reset_index()
 recur=rec[rec['T']>=2].groupby(K[:2]).ngroups
 used=set();chosen=[]
 for row in y.groupby(K[:4]).size().reset_index(name='count').sort_values(['count']+K[:4],ascending=[False]+[True]*4).itertuples(index=False):
  if used.isdisjoint(row[:4]):
   used.update(row[:4]);chosen.append(row[:4])
 counts=[len(u),u.groupby(K[:2]).ngroups,len(y),y.groupby(K[:2]).ngroups,len(chosen),recur]
 print(e,'groups, pairs, retained groups, retained pairs, greedy disjoint subset, recurrent pairs',counts)
 if e==.1:
  assert counts==[169,39,65,12,6,11]
  rep=rec.groupby(K[:2])['T'].max().reset_index(name='max_repeat_T')
  rep['greedy_subset']=[tuple(row[:2]) in {j[:2] for j in chosen} for row in rep.itertuples(index=False)]
  rep.to_csv('recurrence.csv',index=False,lineterminator='\n')
  assert sum(rep.greedy_subset)==6
 else: assert counts[:4]==[109,27,29,8]
f=pd.read_csv(root/'p311/S9A.csv')
assert len(f)==11
g=f.merge(x,on=K+['sol'],validate='1:1')
assert len(g)==11 and all(np.allclose(g[k+'_x'],g[k+'_y'])for k in ['r','lo','hi','S'])
assert f.r.max() + np.log(1.1/.9)<0
print('Figure 4D',f.r.min(),f.r.max(),f.r.max()-f.r.min())
print('all signed interval checks passed')
