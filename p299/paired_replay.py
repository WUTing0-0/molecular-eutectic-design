"""python paired_replay.py path/to/p292/windows.csv (v1.11.0 or later, width ties at 1e-9)
Run beside tie_status.csv, a derived description of tied intersections."""
import sys
from pathlib import Path
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
w=pd.read_csv(sys.argv[1] if len(sys.argv)>1 else root.parent/'p292/windows.csv')
assert len(w)==13617 and not w.duplicated(['id','temp']).any()
assert ((w.lowerScore==50)==(w.obs.abs()<=1e-9)).all()
w['advantage']=w.obs.abs()*(w.lowerScore/50-1)
w=w[w.zone_all.isin(['between','above'])].copy()
def matched(a):
    return a[a.groupby('id').zone_all.transform('nunique')==2].copy()
def means(a):
    return a.groupby(['fixed','id','zone_all']).advantage.mean().unstack()
q=matched(w)
assert len(q)==4801 and q.id.nunique()==669
g=means(q)
print('paired',len(g),g.mean())
n=means(matched(q[q.obs.abs()>1e-9]))
print('nonzero',len(n),n.mean())
s=matched(q[q.obs.abs()>=.05])
print('resolved',s.id.nunique(),s.groupby(['id','zone_all']).lowerScore.mean().unstack().mean())
h=g.groupby(level=0).mean()
y=h.between-h.above
print('by component',len(h),h.mean(),np.quantile(np.random.default_rng(299).choice(y,(10000,len(y))).mean(1),[.025,.975]))
vals=[]
for doi in sorted(set(q.doi1)|set(q.doi2)):
    v=means(matched(q[(q.doi1!=doi)&(q.doi2!=doi)]))
    vals.append((v.between-v.above).mean())
print('omit source',len(vals),min(vals),max(vals))
e=q[q.obs.abs()<=1e-9].merge(pd.read_csv(root/'tie_status.csv'),on=['id','temp'],how='outer',validate='1:1',indicator=True)
assert e._merge.eq('both').all()
print(pd.crosstab(e.zone_all,e.status))
assert np.allclose(g.mean()[['between','above']],[.180502,-.010739],atol=.000002)


print(q.groupby([q.doi1.eq(q.doi2),'id','zone_all']).advantage.mean().unstack().groupby(level=0).agg(['count','mean']))
print('decrease and increase',(g.between>g.above+1e-9).sum(),(g.between+1e-9<g.above).sum())

assert len(n)==154 and len(vals)==67 and len(g)==669
assert (g.between>g.above+1e-9).sum()==563 and (g.between+1e-9<g.above).sum()==79
assert pd.crosstab(e.zone_all,e.status).loc[['above','between'],['full common span','zero width']].values.tolist()==[[1911,269],[79,647]]
assert len(s)==254 and s.id.nunique()==75
assert np.allclose([min(vals),max(vals)],[0.170897,0.203726],atol=1e-6)
assert q.loc[q.doi1.eq(q.doi2),'id'].nunique()==224
