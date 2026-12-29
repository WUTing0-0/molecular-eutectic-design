"""Check matched saturation and limiting-activity contrasts. Run from any directory."""
from pathlib import Path
import numpy as np
import pandas as pd
root = Path(__file__).resolve().parent
s = pd.read_csv(root / 'fixed.csv')
g = pd.read_csv(root / 'dilute.csv')
for frame in (s, g):
    assert ((frame.lo <= frame.q) & (frame.q <= frame.hi)).all()
assert set(s.doi).isdisjoint(g.doiB)
k = ['doi', 'solventB', 'solventC', 'T', 'P', 'method']
assert not s.duplicated(k + ['solute']).any()
s['resolved'] = (s.lo > 0) | (s.hi < 0)
assert (len(s), s.doi.nunique(), s.solute.nunique(), s.resolved.sum()) == (2096, 66, 68, 1577)
assert s.groupby('doi').resolved.any().sum() == 60
print('Saturation, per-study median fraction separated', s.groupby('doi').resolved.mean().median())
print(s.groupby('edit').resolved.agg(['size', 'sum']))
d = s.merge(s, on=k, suffixes=('1', '2'))
d = d[d.solute1 < d.solute2].copy()
d['separated'] = (d.lo1 > d.hi2) | (d.lo2 > d.hi1)
d['opposite'] = ((d.lo1 > 0) & (d.hi2 < 0)) | ((d.lo2 > 0) & (d.hi1 < 0))
assert (len(d), d.doi.nunique(), d.separated.sum(), d.opposite.sum()) == (84, 3, 43, 12)
print(d.groupby('doi')[['separated','opposite']].sum())
t = d[(d.doi == '10.1021/acs.jced.7b00714') & (d['T']==298.15)]
assert ((abs(t.q1-.305898)<1e-6) & (abs(t.q2-.088430)<1e-6) & t.separated).sum() == 1
a = ['doiB','idB','idC','T','P','ref','methodB']
assert not g.duplicated(a+['sol']).any()
z = g.groupby(a).agg(n=('sol','size'), high_lower=('lo','max'), low_upper=('hi','min'))
z = z[z.n>=2]
assert (len(g),g.doiB.nunique(),len(z)) == (423,7,40)
assert (z.high_lower > z.low_upper).sum()==12
assert ((z.high_lower>0)&(z.low_upper<0)).sum()==0
print('Dilute, separated by study', z[z.high_lower>z.low_upper].reset_index().doiB.value_counts())
p = pd.read_csv(root / 'overlap.csv')
assert np.allclose(p.dr-p.dl,p.dw)
assert np.allclose(p.iloc[0][['dl','dr','dw','dg']].astype(float),[-.173962,-.090093,.083869,.107681],atol=1e-6)
print('Four-branch overlap',p[['dl','dr','dw','dg']])
