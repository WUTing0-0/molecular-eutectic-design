"""Recompute signs, magnitude ties, exclusions and sensitivity to incomplete primary texts."""
from pathlib import Path
import pandas as pd
import numpy as np
base=Path(__file__).resolve().parent
def read(f):return pd.read_csv(base.parent/f)
eps=1e-9
def sig(v):
    assert np.isfinite(v).all()
    return np.sign(v).where(v.abs()>eps,0)
k=['id','temp']
w=read('p292/windows.csv')
assert len(w)==13617 and not w.duplicated(k).any()
t=read('p316/ties.csv')
z=w.merge(t,on=k,how='left',validate='1:1')
assert ((z.obs.abs()<=eps)&z.obs.ne(0)).equals(z.previous_score.notna())
assert z.lowerScore.eq(50).equals(sig(z.obs).eq(0))
assert w.lowerScore.value_counts().to_dict()=={50:8782,100:3976,0:859}
assert not z.loc[z.previous_score.notna(),'obs'].abs().gt(1.12e-16).any()
print('Former non-ties',z.groupby(['zone_all','previous_score']).size())
for version in ('p294','p298'):
    b=read(version+'/comparisons.csv').merge(w,on=k,validate='1:1')
    assert len(b)==len(w) and b.lowerScore_x.equals(b.lowerScore_y) and np.allclose(b.obs_x,b.obs_y,atol=eps,rtol=0)
for score in [z.previous_score.fillna(z.lowerScore),z.lowerScore]:
    z['adv']=z.obs.abs()*(score/50-1)
    a=z.pivot_table(index='id',columns='zone_all',values='adv')[['between','above']].dropna()
    assert len(a)==669 and sig(a.above-a.between).value_counts().to_dict()=={-1:563,1:79,0:27}
    print('Matched temperature zones',a.mean().to_dict())
for ok in [w.obs.abs()>=.05,(w.obs.abs()>=.05)&w.u2.notna()]:
    print('Resolved width contrasts',w[ok].groupby('zone_all').size())
b=read('p306/interior.csv').merge(w,on=k,validate='1:1')
u=b.lowerScore.eq(100)
assert len(b)==93 and u.sum()==63 and (u&(sig(b.L1-b.L0)*sig(b.R1-b.R0)>0)).sum()==21
s=read('p292/states.csv').merge(read('p316/edge_displacements.csv'),on=k+['side'],validate='m:1')
assert len(s)==2652
s['S']=(s.u10-s.u00+s.u11-s.u01)/2
s['L']=(s.u01-s.u00+s.u11-s.u10)/2
s['opp']=sig(s.S)*sig(s.L)
s['dom']=sig(s.S.abs()-s.L.abs())
assert np.allclose(s.S+s.L,s.u11-s.u00,atol=eps,rtol=0)
print('Observed comparisons, sign product',s.groupby(['side','model','opp']).size())
r=read('p298/boundaries_audit.csv')
for row in r[r.subset.eq('all')].itertuples():
    a=s[s.side.eq(row.side)&s.model.eq(row.model)&s.obs.abs().ge(row.abs_shift)]
    assert len(a)==row.n
    for pred,n,mae in [(a.u11-a.u00,row.signModel,row.MAEmodel),(a.ideal,row.signIdeal,row.MAEideal)]:
        assert (sig(pred)*sig(a.obs)>0).sum()==n and abs((pred-a.obs).abs().mean()-mae)<eps
j=s[s.side.eq('L')].merge(read('p292/stress.csv'),on=k+['model'],validate='1:1')
assert not j.dom.eq(0).any()
j['both']=(sig((j.u10-j.u00).abs()-(j.u11-j.u10).abs())>0)&(sig((j.u11-j.u01).abs()-(j.u01-j.u00).abs())>0)
h=j.groupby(k).agg(dom=('dom','min'),both=('both','all'),missing=('missing','any'),robust=('robust','all'))
h=h[h.dom>0]
print('Dominance',len(h),h.both.sum(),h.robust.sum(),h.missing.sum())
assert (len(h),h.both.sum(),h.robust.sum(),h.missing.sum())==(201,198,120,19)
q=read('p298/states.csv.gz').query('eligible').copy()
mods=['U2','HANNA','SAC']
common=q[[m+'valid' for m in mods]].all(axis=1)
assert len(q)==48624 and common.sum()==46847
def classify(x,m):
    a,b,c,d=x[[m+'L'+i for i in ('00','10','01','11')]].values.T.astype('int64')
    S=b-a+d-c
    L=c-a+d-b
    first=np.sign(abs(b-a)-abs(d-b))
    last=np.sign(abs(d-c)-abs(c-a))
    assert np.all(S+L==2*(d-a))
    return pd.DataFrame(dict(opposed=S*L<0,reinforcing=S*L>0,zero=S*L==0,larger=abs(S)>abs(L),equal=abs(S)==abs(L),strict=first*last<0,changed=(first>0)!=(last>0)),index=x.index)
def counts(x,m):
    y=classify(x,m)
    out=y.groupby(x.family).sum()
    out['n']=x.groupby('family').size()
    assert out[['opposed','reinforcing','zero']].sum(axis=1).equals(out.n)
    return out.assign(model=m).reset_index()
all_u=counts(q,'U2')
print(all_u.to_string(index=False),all_u.sum(numeric_only=True))
assert all_u[['opposed','reinforcing','zero','larger','strict','changed']].sum().tolist()==[20651,24795,3178,38240,3364,4054]
old=q[q.before]
cl=lambda x: x.reinforcing.astype(int)-x.opposed.astype(int)
pre,post=[cl(classify(old,m)) for m in ['old','U2']]
print('Revision, sign class cross-tab',pd.crosstab(pre,post))
print('Three-state/sign-resolved consistency',pre.eq(post).sum(),((pre*post)>0).sum(),(pre*post!=0).sum())
f=q[common].copy()
for m in mods:
    v=classify(f,m)
    f[m]=v.opposed
    f[m+'nz']=~v.zero
coords=q.loc[q.family.eq('phenol'),['fixed','temp']].drop_duplicates()
f=f[f.family.eq('ketone')].merge(coords,validate='m:1')
for y in [f,f[f[[m+'nz' for m in mods]].all(axis=1)]]:
    o=y.groupby(['OH','fixed','temp'])[mods].mean().groupby(level=[0,1]).mean()
    print('Figure 4B',len(y),o.groupby(level=0).size().to_dict(),o.groupby(level=0).mean())
ket=read('p298/ketones.csv.gz')
a=ket[[m+c for m in mods for c in 'sl']]
assert a.notna().all().all()
a=a[(a!=-9999).all(axis=1)]
assert len(a)==19532 and (a.abs()>=10.24).all(axis=1).sum()==12925
print('Further ketones, terms equal to zero',a.eq(0).sum())
e=read('p306/extension/regimes.csv')
assert e.rev.sum()==162 and (e.diff1*e.diff2<0).sum()==162
rr=read('p306/extension/scores.csv')
assert not rr.duplicated(['id','model']).any() and not rr.hit[~rr.obs].any()
print('Historical crossing benchmark',rr.groupby('model').agg({'obs':['size','sum'],'hit':'sum','direction':'sum'}))
a=read('p298/formulation.csv')
assert len(a)==4806 and not a.duplicated(['task','method']).any()
print('Design tasks',a.groupby('method')[['issue','known','validated']].sum())
omit=set(read('p316/omitted_sources.csv').doi)
def without(a):return a[~(a.doiB.isin(omit)|a.doiC.isin(omit))]
x=read('p306/extension/data.csv')
keys=['doiB','doiC','idB','idC','T']
for a,n,tests,passed in [(x,5048,736,8),(without(x),4687,685,0)]:
    z=a.groupby(keys).agg(lo=('m','min'),hi=('m','max'),sol=('sol','nunique')).query('sol>=2')
    print('Fig 4C',len(a),len(z),(z.lo*z.hi<0).sum())
    assert (len(a),len(z),(z.lo*z.hi<0).sum())==(n,tests,passed)
c=read('p310/contrasts.csv')
assert len(c)==len(without(c))==55464
d=np.log(1.1/.9)
z=c.assign(plus=c.r>c.hi+d,minus=c.r<c.lo-d,stable=(c.lo>0)|(c.hi<0)).groupby(keys+['P','method']).agg(plus=('plus','any'),minus=('minus','any'),stable=('stable','all'),low=('r','min'),high=('r','max')).reset_index()
z=z[z.plus&z.minus&z.stable]
def pairs(z):return z[['idB','idC']].drop_duplicates().shape[0]
a=z[(z.low>d)|(z.high< -d)]
assert (len(z),pairs(z),len(a),pairs(a))==(169,39,65,12)
assert not set(read('p315/source_index.csv').DOI)&omit
print('Independent source exclusions confirmed. See p315/paired_review.py for branch and bracket checks.')
