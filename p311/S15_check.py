"""Run from the repository root. Rebuild Table S15 and the ranking counts."""
from pathlib import Path
import numpy as np,pandas as pd
path=Path(__file__).resolve().parents[1]/'p310'
df=pd.read_csv(path/'contrasts.csv')
m=pd.read_csv(path/'features.csv',index_col=0)
K=['idB','idC','doiB','doiC','T']
def counts(q):
 a=q.drop_duplicates(K[:2])
 flags=m.loc[a.idB].to_numpy()!=m.loc[a.idC].to_numpy()
 return [len(a),int(flags.any(axis=1).sum()),*flags.sum(axis=0)]
out={}
for e in [0,.1,.2]:
 b=df[df.stress20==1] if e==.2 else df
 r=b.groupby(K).agg(l=('r','min'),u=('r','max'),n=('sol','size'),S=('S','first'),low=('lo','first'),high=('hi','first')).reset_index().query('n>=2').copy()
 if e==0:
  out['Eligible']=counts(r)
  r.low=r.S;r.high=r.S
 x=np.log((1+e)/(1-e))
 w=r[(r.low*r.high>0)&(r.l+x<r.low)&(r.u-x>r.high)]
 if e==.1:
  same=(w.l*w.u>0)
  rev=(w.l+x<0)&(w.u-x>0)
  result=(len(w),same.sum(),rev.sum(),(~(same|rev)).sum())
  assert result==(169,74,79,16)
  print('total, unchanged, resolved reversal, unresolved reversal',result)
 out[e]=counts(w)
 def cross(a):
  y=a.drop_duplicates(K[:2])
  return int((((y.idB.map(m.nitrile)-y.idC.map(m.nitrile))*(y.idB.map(m.primary_amide)-y.idC.map(m.primary_amide)))==-1).sum())
 assert cross(r)==12 and cross(w)==(5 if e==0 else 0)
 print('Nitrile/primary amide exclusive flags',e,cross(r),cross(w))
t=pd.DataFrame(out,index=['All','Any flag',*m.columns])
assert t.loc['All'].tolist()==[1434,619,39,27]
assert t.loc['primary_amide'].tolist()==[187,78,0,0]
print(t)
