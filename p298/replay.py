"""Recompute the four-limit statistics from integer grid coordinates."""
from pathlib import Path
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
data=pd.read_csv(root/'states.csv.gz')
assert len(data)==168327 and not data.duplicated(['fixed','edit','temp']).any()
assert data.groupby('temp').size().eq(18703).all()
assert (data.before.sum(),data.orientation_only.sum(),data.eligible.sum())==(49049,49023,48624)
q=data.loc[data.eligible].copy()
assert len(q)==48624 and q.edit.nunique()==37

def terms(t,model):
    a,b,c,d=t[[model+'L'+s for s in ('00','10','01','11')]].values.T
    assert (np.minimum(a,d)>0).all() and (np.minimum(b,c)>=0).all()
    assert np.max([a,b,c,d])<=512
    s=(b-a+d-c)/1024
    l=(c-a+d-b)/1024
    assert np.all(s+l==(d-a)/512)
    return pd.DataFrame(dict(dom=abs(s)>abs(l),opp=s*l<0,I=(d-c-b+a)/512,
        flip=(abs(b-a)>abs(d-b))!=(abs(d-c)>abs(c-a))),index=t.index)

u=terms(q,'U2')
assert (u.dom.sum(),u.opp.sum(),u.flip.sum())==(38240,20651,4054)
a=q.loc[q.before]
old=terms(a,'old')
dif=(old.I-u.loc[a.index,'I']).abs()
assert (len(a),(dif>0).sum(),(dif>=.05).sum())==(48512,5429,431)
assert (old.dom==u.loc[a.index,'dom']).sum()==48496
assert (old.opp==u.loc[a.index,'opp']).sum()==47638
assert (len(q[~q.sensitive]),u.loc[~q.sensitive,'dom'].sum())==(41486,34560)
print('Fig 4A: count, fraction solid larger, fraction opposing')
print(u.groupby(q.family).agg({'dom':['size','mean'],'opp':'mean'}))
for fam,v in q.groupby('family'):
    g=u.loc[v.index].groupby(v.edit).opp.mean()
    loo=(g.sum()-g)/(len(g)-1)
    print('S6',fam,len(g),g.mean(),loo.min(),loo.max())
def matched(t):
    return t.groupby([q.fixed,q.temp,q.family]).mean().unstack()
w=matched(u.opp)[['phenol','ketone']].dropna().groupby(level=0).mean()
assert (len(w),(w.phenol>w.ketone).sum())==(319,244)
models=['U2','HANNA','SAC']
common=q[q[[m+'valid' for m in models]].eq(True).all(axis=1)]
assert len(common)==46847
large={}
coords=q.loc[q.family=='phenol',['fixed','temp']].drop_duplicates()
for m in models:
    v=terms(common,m)
    large[m]=v.I.abs()>=.05
    a=common.join(v).query("family=='ketone'").merge(coords,validate='many_to_one')
    assert a.OH.notna().all()
    summary=a.groupby(['OH','fixed','temp']).opp.mean().groupby(level=[0,1]).mean().groupby(level=0).agg(['size','mean'])
    assert list(summary['size'])==[237,79]
    print('Fig 4B',m,summary)
    w=matched(large[m]).dropna()
    assert len(w)==882 and w.index.get_level_values(0).nunique()==189
    print('S11 matched',m,w.groupby(level=0).mean().nitrile.mean())
z=pd.DataFrame(large)
s=z.groupby(common.family).mean()
s['n']=z.groupby(common.family).size()
s['all']=z.all(axis=1).groupby(common.family).sum()
assert (s.loc['nitrile','n'],s.loc['nitrile','all'])==(2104,108)
print('S11',s)
d=pd.read_csv(root/'ketones.csv.gz')
assert len(d)==37415 and not d.duplicated(['anchor','group','temp']).any()
q=d[[m+c for m in models for c in ['s','l']]]
d=d[(q!=-9999).all(axis=1)].copy()
assert len(d)==19532
for m in models:d[m]=(d[m+'s']*d[m+'l']<0)
print('S10',d.groupby('type')[models].mean().join(d.groupby('type').size().rename('n')))
print('Median solid shift',d.groupby('group')[[m+'s' for m in models]].median()/1024)
t=d[(q.loc[d.index].abs()>=10.24).all(axis=1)]
assert len(t)==12925
print('Strong shifts',t.groupby(~t.type.isin(['other','phenol']))[models].mean())
