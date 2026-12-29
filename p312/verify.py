"""Consistency tests against archived inputs and the manuscript result sets."""
import pandas as pd, numpy as np
from pathlib import Path
b=Path(__file__).resolve().parent
read=lambda n: pd.read_csv(b/(n+'.csv'))
t=read('cases12')
assert t.groups.sum()==65 and len(t)==12 and len(set(t.id_high)|set(t.id_low))==16
assert t.other.value_counts().iloc[:2].tolist()==[5,3]
r=read('matched65')
assert len(r)==358 and r.sol.nunique()==17
assert np.allclose(r.effect/r.S.abs(),r.r/r.S-1)
assert r.margin.min()>0 and r[r.side=='offset'].effect.max()<0
assert (r[r.side=='reinforce'].effect>0).all()
c=read('scores')
def get(a,b,metric):
 return c[(c.start==a)&(c.end==b)&(c.cohort=='exclude39')&(c.metric==metric)].iloc[0]
for a,n,j in [('ethanol',173,126),('methanol',119,77)]:
 q=get(a,'ethyl acetate','hbd')
 assert (q.eligible,q.matched)==(n,j)
assert get('methanol','ethyl acetate','logP').matched==77
u=read('paired_controls')
for a,n,x,y,z in [('ethanol',121,95,62,69),('methanol',85,60,35,50)]:
 q=u[(u.cohort=='exclude39')&(u.alcohol==a)]
 assert (len(q),int((q.from_alcohol>0).sum()),int((q.from_ester>0).sum()))==(n,x,y)
 d=2*np.log(1.1/0.9)
 assert ((q.from_alcohol>d)&(q.alcohol_to_methyl_acetate>d)).sum()==z
 original=pd.read_csv(b.parent/'p311/S9B.csv')
 assert not (set(original.idB)|set(original.idC))&(set(q.idB)|set(q.idC))
 assert read('omit_'+a+'_doi').difference.min()>.23
 assert read('omit_'+a+'_id').difference.min()>.23
print('P311/P312 checks passed')
