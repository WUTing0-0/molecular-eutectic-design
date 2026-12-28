"""Recompute manuscript statistics from derived contrasts, without raw curves."""
from pathlib import Path
import pandas as pd
import numpy as np

root = Path(__file__).resolve().parent
w = pd.read_csv(root/'windows.csv')
assert len(w)==13617 and w.id.nunique()==1513 and not w.duplicated(['id','temp']).any()
a = w[w.both & (w.obs.abs()<.05)]
print('Interior, similar width, shifted midpoint, disjoint:',w.both.sum(),len(a),(a.dM.abs()>=.05).sum(),a.disjoint.sum())
assert (w.both.sum(),len(a),(a.dM.abs()>=.05).sum(),a.disjoint.sum())==(93,16,8,4)
e = pd.read_csv(root/'states.csv')
assert not e.duplicated(['id','temp','side','model']).any()
assert e.groupby(['id','temp','side']).size().eq(3).all()
print('Matched boundaries:',e.groupby('side').size()//3)
x = e[e.side=='L'].copy()
s1,s2 = x.u10-x.u00,x.u11-x.u01
l1,l2 = x.u11-x.u10,x.u01-x.u00
x['larger'] = abs((s1+s2)/2)>abs((l1+l2)/2)+1e-9
x['orders'] = (abs(s1)>abs(l1)+1e-9)&(abs(s2)>abs(l2)+1e-9)
x = x.merge(pd.read_csv(root/'stress.csv'),on=['id','temp','model'],validate='one_to_one')
g = x.groupby(['id','temp'])
counts = [len(g),g.larger.all().sum(),g.orders.all().sum(),g.robust.all().sum(),g.missing.any().sum()]
print('Low-A, larger, both orders, stress, any missing:',counts)
assert counts==[218,201,198,120,25]
z = w[w.obs.abs()>=.05].groupby(['id','zone_all']).lowerScore.mean().unstack()[['between','above']].dropna()
print('Paired regime scores:',len(z),z.mean().to_dict())
assert len(z)==75 and np.allclose(z.mean(),[66.920635,24])
b = w.dropna(subset=['u2'])
resolved = b.obs.abs()>=.05
assert len(b)==11322 and resolved.sum()==3054
for name,use in [('ideal',b.u2.isna()),('full',b.u2.notna()),('tie',b.Sat.abs()<=1e-8),('overlap',b.overlap)]:
    y = b.Sat.mask(use,b.u2)
    sign = np.sign(y.where(y.abs()>1e-8,0))
    score = (50*(1+np.sign(b.obs*sign)))[resolved]
    print(name,'calls, score, equal fixed, loss:',use.sum(),score.mean(),score.groupby(b.fixed).mean().mean(),((b.obs.abs()-b.obs*sign)/2).mean())
    if name=='tie':
        assert use.sum()==3458 and round(score.mean(),2)==94.81
    if name=='full':
        assert round(score.mean(),2)==94.29
