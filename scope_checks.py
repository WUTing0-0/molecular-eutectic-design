"""Additional sensitivity checks for the submitted text.
Run python scope_checks.py from the repository root.
These are descriptive reanalyses of paired observations, with no model refitting.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
base=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent
out=Path(__file__).resolve().parent
def read(name):return pd.read_csv(base/name)
tol=1e-9
k=['id','temp']
w=read('p292/windows.csv')
c=read('p298/comparisons.csv')
u=w.merge(c[k+['obs','lowerScore','l','r','zone_all']],on=k,suffixes=['','_c'],validate='1:1')
assert len(u)==len(w)==len(c)==13617 and u.id.nunique()==1513
assert (u.zone_all==u.zone_all_c).all() and (u.lowerScore==u.lowerScore_c).all()
assert np.allclose(u.obs,u.obs_c,rtol=0,atol=tol)
u['adv']=u.obs.abs()*(u.lowerScore/50-1)
u['span']=u.r-u.l
assert u.groupby('id').span.nunique().eq(1).all()
i=read('p306/interior.csv').merge(u,on=k,validate='1:1')
assert len(i)==93 and i.both.all() and i.zone_all.eq('below').all()
assert np.allclose(i.obs,i.R1-i.L1-i.R0+i.L0,atol=tol,rtol=0)
v=i[i.adv>tol].copy()
# In the source files 0/1 are curve labels, not a common orientation by melting point.
v['orig']=np.where(v.obs>0,0,1)
for l in ['L','R']:
 v['old'+l]=np.where(v.orig==0,v[l+'0'],v[l+'1'])
 v['new'+l]=np.where(v.orig==0,v[l+'1'],v[l+'0'])
v['old_mid']=(v.oldL+v.oldR)/2
v['lost']=v.oldR-v.oldL-(np.minimum(v.newR,v.oldR)-np.maximum(v.newL,v.oldL)).clip(lower=0)
v['gap']=np.maximum(v.newL-v.old_mid,v.old_mid-v.newR)
v['miss_mid']=v.gap.gt(tol)
v['miss_part']=v.lost.gt(tol)
assert v.miss_part.equals((v.dM.abs()>v.adv/2+tol))
assert v.miss_mid.equals((v.dM.abs()>(v.newR-v.newL)/2+tol))
assert not (v.miss_mid&~v.miss_part).any()
assert len(v)==63 and v.miss_part.sum()==21
print('Widening, loss, midpoint excluded:',len(v),v.miss_part.sum(),v.miss_mid.sum())
print(v.loc[v.miss_mid,k+['old_mid','newL','newR','gap','doi1','doi2']].to_string(index=False))
v[k+['fixed','doi1','doi2','orig','oldL','oldR','newL','newR','old_mid','adv','lost','gap','miss_part','miss_mid']].to_csv(out/'midpoint_check.csv',index=False,lineterminator='\n')
z=read('p315/representatives.csv')
assert len(z)==z.id.nunique()==78
assert np.allclose(z.r-z.S,z.q,atol=tol,rtol=0)
a=z.Smin-z.cp
b=z.Smax+z.cp
# Use sign tests directly, avoiding division by S.
pos=(a>tol)&(z.max2<a-tol)
neg=(b<-tol)&(z.min2>b+tol)
z['partial']=(pos&(z.min2>tol))|(neg&(z.max2<-tol))
assert z.both.equals(pos|neg)
f=read('Fig4C.csv')
assert set(z.id[z.partial])==set(f.id[f.partial])
print('Opposition, partial, within source, strict:',z.both.sum(),z.partial.sum(),(z.partial&z.same).sum(),(z.partial&z.strict).sum())
records=[]
for unit in ['source','A']:
 for value in sorted(set(z.doi1)|set(z.doi2) if unit=='source' else set(z.fixed)):
  r=z[(z.doi1!=value)&(z.doi2!=value)] if unit=='source' else z[z.fixed!=value]
  records.append((unit,value,len(r),r.both.sum(),r.partial.sum(),r.loc[r.partial,'fixed'].nunique()))
h=pd.DataFrame(records,columns=['drop_type','omit','n','opposition','partial','distinct_A_partial'])
print(h.groupby('drop_type').agg({'n':['min','max'],'opposition':['min','max'],'partial':['min','max']}))
h.to_csv(out/'source_omissions.csv',index=False,lineterminator='\n')
lines=[]
for subset in ['all','same DOI','different DOI','nonzero both regimes']:
 for cutoff in [.5,.7,.8,.9] if subset=='all' else [.5]:
  r=u[u.span>=cutoff-tol]
  if subset=='same DOI':r=r[r.doi1==r.doi2]
  if subset=='different DOI':r=r[r.doi1!=r.doi2]
  if subset=='nonzero both regimes':r=r[r.adv.abs()>tol]
  z=r.pivot_table(index='id',columns='zone_all',values='adv')[['between','above']].dropna()
  y=z.join(r.drop_duplicates('id').set_index('id')[['fixed','span']])
  t=y.groupby('fixed')[['between','above']].mean()
  if cutoff==.5 and subset=='all':
   assert len(z)==669 and (z.between-z.above>tol).sum()==563
   assert np.isclose((z.between-z.above).mean(),.19124,atol=.000005)
   y.to_csv(out/'paired_regimes.csv',lineterminator='\n')
  lines.append((subset,cutoff,len(y),len(t),z.between.mean(),z.above.mean(),(z.between-z.above>tol).sum(),(t.between-t.above).mean(),y.span.max()))
res=pd.DataFrame(lines,columns=['selection','min_span','pairs','retained_A','between','upper','n_declined','equal_A_decline','max_span'])
res.to_csv(out/'span_check.csv',index=False,lineterminator='\n')
print(res.round(6).to_string(index=False))
