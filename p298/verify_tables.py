from pathlib import Path
import numpy as np
import pandas as pd
p=Path(__file__).resolve().parent
def read(n):return pd.read_csv(p/(n+'.csv'))
d=read('corners')
assert not d.duplicated(['id','temp','K','shift_B','shift_C']).any()
assert len(d)==93*9
d['sep']=d.eligible&(d.gap>0)
d['sim']=d.eligible&(d.abs_dW<.05)
a=d.groupby(['id','temp','K'])[['sep','sim']].all().reset_index()
b=a[(a.K==0)&a.sim]
assert len(b)==16 and b.sep.sum()==4
g=a.merge(b.loc[b.sep,['id','temp']])
for delta in [0,1,2]:
 s=g[g.K==delta]
 print('Offset, disjoint, disjoint and similar:',delta,s.sep.sum(),(s.sep&s.sim).sum())
 assert (s.sep.sum(),(s.sep&s.sim).sum())==[(4,4),(3,0),(0,0)][delta]
w=read('comparisons')
for r in read('thresholds').query("set=='all'").itertuples():
 t=w[w.zone_all.isin(['between','above'])&w.obs.abs().ge(r.abs_dW)]
 z=t.groupby(['id','zone_all']).lowerScore.mean().unstack().dropna()
 assert len(z)==r.n and np.allclose(z[['between','above']].mean(),[r.middle,r.upper])
 print('Width cutoff, n, scores:',r.abs_dW,r.n,r.middle,r.upper)
s=read('S52_current').set_index('set')
assert s.loc['all','n']-s.loc['noAxis','n']==14
assert s.loc['all','n']-s.loc['no11','n']==11
assert (s.U2<s.HANNA).all() and (s.HANNA<s.SAC).all() and (s.SAC<s.Ideal).all()
b=read('boundaries_audit').query("subset=='persistent' and abs_shift==0")
assert len(b)==3 and (b.signModel==120).all() and (b.signIdeal==120).all()
print('All checks passed.')
h=read('formulation')
assert len(h)==801*6 and not h.duplicated(['task','method']).any()
a=h.pivot(index='task',columns='method',values='known')
b=h.pivot(index='task',columns='method',values='validated')
assert (a.C&a.U).sum()==422 and a.all(axis=1).sum()==410
assert b[a.C].U.sum()==411 and b[a.C].C.sum()==413
assert ((b.C&~b.U)&a.C).sum()==4 and ((b.U&~b.C)&a.C).sum()==2
assert b[a.all(axis=1)].sum().to_dict()==dict(C=403,H=403,Rank=403,S=405,U=403,i=400)
t=read('Data_S24')
assert (t.feasible==t.hit+t.abstain+t.uncovered+t.unsupported).all()
print('Table 3 and S3 counts checked.')
