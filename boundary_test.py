"""Reproduce Fig. 4C and the endpoint comparison in S23. Run from the repository root.
Uses the inputs in p292 and p315. The two cohorts must be kept separate."""
import numpy as np
import pandas as pd
from pathlib import Path
import sys
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
out=Path(__file__).resolve().parent
def read(f):return pd.read_csv(base/f)
t=1.e-9
p=read('p315/representatives.csv')
assert len(p)==p.id.nunique()==78
assert (abs(p.r-p.S-p.q)<t).all()
def interval(p,heat):
 z=p.copy()
 a=z.Smin-z.cp*heat
 b=z.Smax+z.cp*heat
 can=(a>t)|(b< -t)
 ok=z.min2.notna()&z.max2.notna()&can
 # Outside [0,1] one can still have compensation if endpoint preference reverses.
 # Never divide by an interval containing zero.
 z['lo']=np.nan
 z['hi']=np.nan
 x=np.column_stack([u[ok]/v[ok] for u in (z.min2,z.max2) for v in (a,b)])
 z.loc[ok,'lo']=x.min(axis=1);z.loc[ok,'hi']=x.max(axis=1)
 z['ratio']=z.r/z.S
 z['opposition']=z.hi.lt(1-t)
 z['partial']=z.opposition&z.lo.gt(t)
 z['overrides']=z.hi.lt(-t)
 assert z.opposition.equals(z['both' if heat else 'bounded'])
 return z
for heat in [False,True]:
 z=interval(p,heat)
 print('heat, robust opposition, partial, overcompensation, distinct A',heat,z.opposition.sum(),z.partial.sum(),z.overrides.sum(),z[z.partial].fixed.nunique())
 assert (z.opposition.sum(),z.partial.sum(),z.overrides.sum())==((12,9,0) if heat else (15,11,0))
d=z[z.opposition].sort_values(['ratio','id']).copy()
d['plot_id']=np.arange(1,len(d)+1)
assert d.ratio.between(d.lo,d.hi).all() and d.strict.sum()==2 and (d.strict&d.partial).sum()==1
print('unflagged, same source, strict, distinct partner pairs', (~d[d.partial].filled).sum(),d[d.partial].same.sum(),d[d.partial].strict.sum(), d[d.partial][['B','C']].drop_duplicates().shape[0])
print(d[['id','plot_id','ratio','lo','hi']].round(3))
d[['plot_id','id','temp','fixed','B','C','doi1','doi2','r','S','q','ratio','lo','hi','partial','strict','filled']].to_csv(out/'Fig4C.csv',index=False,lineterminator='\n')
m=read('p315/matched.csv')
a=m.merge(read('p292/states.csv').query('side=="L"'),on=['id','temp','model'],validate='1:1')
assert len(a)==114 and (a.groupby(['id','temp']).size()==3).all()
assert ((a.u00>0)&(a.u11>0)&(a.u00<1)&(a.u11<1)).all()
a['r_data']=a.S+a.q
a['r_model']=np.log1p(-a.u11)-np.log1p(-a.u00)
a['q_model']=a.r_model-a.S
a['abs_error']=(a.r_data-a.r_model).abs()
a['reference_error']=a.q.abs()
a['defined']=a[['S','q','q_model']].abs().min(axis=1).gt(t)
a['same_sign']=a.defined&(np.sign(a.q)==np.sign(a.q_model))
assert a.defined.all()
a.to_csv(out/'endpoint_replay.csv',index=False,lineterminator='\n')
for name,x in [('all',a),('assigned',a[a.tag])]:
 j=x.groupby(['id','temp'])
 print(name,'trios, all match (log), all match (four states)',len(j),j.same_sign.all().sum(),j.match.all().sum())
 print(x.groupby('model').agg(n=('id','size'),curves=('id','nunique'),matched=('same_sign','sum'),MAE=('abs_error','mean'),null=('reference_error','mean')))
 assert list(x.groupby('model').same_sign.sum())==([19,20,18] if name=='all' else [4,6,3])
 assert (len(j),j.same_sign.all().sum(),j.match.all().sum())==((38,7,6) if name=='all' else (10,1,3))
print('If S is identical in both comparisons, the error in q is exactly the error in r.')

assert np.allclose(a.q_model-a.q,a.r_model-a.r_data,rtol=0,atol=1e-12)
assert a.id.nunique()==31 and (~d[d.partial].filled).sum()==6
assert np.allclose(a.groupby('model').abs_error.mean(),[.1253,.1188,.1402],rtol=0,atol=5e-5)
assert abs(a.reference_error.mean()-.1072)<5.e-5
