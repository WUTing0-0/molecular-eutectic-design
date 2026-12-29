"""Reproduce the post hoc interval and attribution checks from the archived boundary sets.
Place this file next to p292, p298 and p306. No new model inputs are used."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
def read(name):
    return pd.read_csv(root/name)
keys=['id','temp']
w=read('p292/windows.csv')
h=read('p306/interior.csv')
j=w.merge(h,on=keys,validate='one_to_one')
assert len(w)==13617 and w.id.nunique()==1513
assert len(j)==w.both.sum()==93 and j.both.all() and j.zone_all.eq('below').all()
l0,l1,r0,r1=j.L0,j.L1,j.R0,j.R1
dR,dL=r1-r0,l1-l0
assert np.allclose(dR-dL,j.obs) and np.allclose((dR+dL)/2,j.dM)
length=np.maximum(0,np.minimum(r0,r1)-np.maximum(l0,l1))
j['excluded']=np.minimum(r0-l0,r1-l1)-length
j['miss']=j.excluded>1e-9
j['strict']=j.excluded>.02
j['gap']=length==0
assert j.miss.eq(j.dM.abs()>.5*j.obs.abs()+1e-9).all()
assert j.miss.eq(dR*dL>0).all() and j.gap.eq(j.disjoint).all()
assert j.lowerScore.isin([0,100]).all()
for name,t in [('interior',j),('lower melting and wider',j[j.lowerScore==100]),('higher melting and wider',j[j.lowerScore==0])]:
    print(name,len(t),'comparisons',t.id.nunique(),'curve pairs',t.fixed.nunique(),'retained molecules')
    print('non-nested, disjoint, lost >.02',t.miss.sum(),t.gap.sum(),t.strict.sum())
    print('non-nested comparisons by pair, by molecule',t.groupby('id').miss.mean().mean(),t.groupby('fixed').miss.mean().mean())
    print('same article',len(t[t.doi1==t.doi2]),t[t.doi1==t.doi2].miss.sum())
assert tuple(j[j.lowerScore==100][['miss','gap','strict']].sum())==(21,1,13)
assert tuple(j[['miss','gap','strict']].sum())==(39,4,26)
# The change in width is defined on shared experimental support.
w['gain']=w.obs.abs()*(w.lowerScore/50-1)
def paired(x):
    a=x[x.zone_all!='below'].groupby(['id','zone_all']).gain.mean().unstack().dropna()
    print(len(a),a.mean().to_dict())
    return a
u=paired(w)
assert len(u)==669 and (u.between-u.above>1e-9).sum()==563
assert len(paired(w[w.obs.abs()>1e-9]))==154
# The same sign in the two observed endpoints must not be confused with a liquid/solid split.
d=read('p292/states.csv')
z=d[d.side=='L'].copy()
a,b,c,e=z.u00,z.u10,z.u01,z.u11
S=((b-a)+(e-c))/2
Q=((c-a)+(e-b))/2
assert np.allclose(S+Q,e-a) and np.allclose(S-Q,b-c)
assert np.allclose((S*S-Q*Q),(e-a)*(b-c))
z['larger']=S.abs()>Q.abs()+1e-9
z['orders']=((b-a).abs()>(e-b).abs()+1e-9)&((e-c).abs()>(c-a).abs()+1e-9)
z['direct']=(e-a)*(b-c)>0
z['interaction']=(e-b-c+a).abs()>=.05-1e-9
assert z.groupby(keys).model.nunique().eq(3).all()
print(z.groupby('model')[['larger','orders','direct','interaction']].sum())
q=z.groupby(keys)[['larger','orders','direct']].all()
assert (len(q),q.larger.sum(),q.orders.sum())==(218,201,198)
assert (q.larger==q.direct).all()
p=read('p292/stress.csv')
q=q.join(p.groupby(keys).robust.all()).join(p.groupby(keys).missing.any())
assert (q.robust&~q.larger).sum()==0
assert (q.robust.sum(),(q.larger&q.missing).sum(),(q.larger&~q.robust&~q.missing).sum())==(120,19,62)
print('Verified interval geometry, paired regimes and four-state attribution.')

assert len(j.merge(z[keys].drop_duplicates(),on=keys,validate='one_to_one'))==38
a=read("shift_summary.csv")
assert len(a)==252 and a.groupby(keys).size().eq(4).all()
assert len(j[j.lowerScore==100].merge(a[a.offset==0],on=keys,validate="one_to_one"))==63
cols=["valid","wider","wider_lost","wider_lost_002"]
b=a.groupby("offset")[cols].sum()
print(b)
assert b.index.tolist()==[0,0.5,1,2] and b.values.tolist()==[[63,63,21,13],[57,53,10,6],[53,46,6,4],[42,25,0,0]]
g=a.pivot(index=keys,columns="offset",values="wider_lost")
assert (g[0]&g[1]).sum()==6
