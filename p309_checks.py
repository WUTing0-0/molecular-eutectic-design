"""Place next to p292, p306, p308 and shift_summary.csv from the analysis archive.
Audit overlap, study concentration, deletion sensitivity and interval geometry.
Run with Python 3, pandas and numpy. No refitting or proprietary inputs."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
root = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
read = lambda f: pd.read_csv(root/f)
w=read('p292/windows.csv')
k=['id','temp']
j=w.merge(read('p306/interior.csv'),on=k,validate='one_to_one')
assert len(j)==93 and j.zone_all.eq('below').all()
m=j.obs/2-j.dM.abs()
assert np.allclose(m,np.minimum(j.L0-j.L1,j.R1-j.R0))
lost=j.R0-j.L0-np.maximum(0,np.minimum(j.R0,j.R1)-np.maximum(j.L0,j.L1))
assert np.allclose(lost,np.minimum(j.R0-j.L0,np.maximum(0,np.maximum(-m,-j.obs))))
j['target']=j.lowerScore.eq(100)
j['non_nested']=j.dM.abs()>j.obs.abs()/2+1.e-9
r=read('shift_summary.csv')
j=j.merge(r[r.offset.eq(1)][k+['wider_lost']],on=k,how='left',validate='one_to_one')
z=read('p292/states.csv')
z=z[z.side=='L'].copy()
assert z.groupby(k).model.nunique().eq(3).all()
z['solid']=((z.u11-z.u00)*(z.u10-z.u01)>0)
q=z.groupby(k).solid.all().to_frame().join(read('p292/stress.csv').groupby(k).robust.all())
assert len(q)==218 and q.solid.sum()==201 and q.robust.sum()==120
a=j.join(q,on=k)
for label,t in [('resolved',a),('gain',a[a.target]),('lost',a[a.target&a.non_nested]),('oneK',a[a.wider_lost.eq(True)])]:
 print(label,len(t),'curves',t.id.nunique(),'A',t.fixed.nunique(),'papers',len(set(t.doi1)|set(t.doi2)),'overlap',t.solid.count(),'larger',t.solid.eq(True).sum(),'persistent',t.robust.eq(True).sum())
print('resolved x model coverage')
print(pd.crosstab(a.dropna(subset=['solid']).non_nested,a.dropna(subset=['solid']).solid))
w['gain']=w.obs.abs()*(w.lowerScore/50-1)
b=w[w.zone_all!='below'].groupby(['id','zone_all']).gain.mean().unstack().dropna()
b=b.join(w.drop_duplicates('id').set_index('id')[['fixed','doi1','doi2']])
b['drop']=b.between-b.above
assert len(b)==669
print('regimes',b.fixed.nunique(),b['drop'].mean(),b.groupby('fixed')['drop'].mean().mean())
for level in ('fixed','doi'):
 cols=['fixed'] if level=='fixed' else ['doi1','doi2']
 vals=[]
 for v in set(b[cols].to_numpy().ravel()):
  t=b[~b[cols].eq(v).any(axis=1)]
  vals.append(t['drop'].mean())
 print('delete one',level,len(vals),min(vals),max(vals))
s=read('p308/fixed.csv')
k=['doi','solventB','solventC','T','P','method']
d=s.merge(s,on=k,suffixes=('1','2'))
d=d[d.solute1<d.solute2]
f=d[((d.lo1>0)&(d.hi2<0))|((d.lo2>0)&(d.hi1<0))]
for h in [d,f]:
 print('co-measured',len(h),h.doi.nunique(),len(h[['solute1','solute2']].drop_duplicates()),len(h[['solventB','solventC']].drop_duplicates()))
 print(h.groupby('doi').size())
print('All checks complete.')
