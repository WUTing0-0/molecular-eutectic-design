"""Cross-checks for the text. Run from the extracted v1.11.0 folder or supply its path as argument."""
import numpy as np,pandas as pd, sys
from pathlib import Path
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
def read(name):return pd.read_csv(base/name)
w=read('p292/windows.csv')
v=read('p306/interior.csv').merge(w,on=['id','temp'],validate='1:1')
assert w.id.nunique()==1513 and len(w)==13617
assert len(v)==93 and (v.zone_all=='below').all()
assert np.allclose(v.obs,(v.R1-v.L1)-(v.R0-v.L0))
q=v.lowerScore==100
lost=((v.R1-v.R0)*(v.L1-v.L0)>0)
assert sum(q)==63 and sum(lost)==39 and sum(lost&q)==21
print('Windows',len(v),v.id.nunique(),sum(q),sum(q&lost),v[q&lost].id.nunique())
for name,x in [('nested',~lost),('excluded',lost),('wider excluding',q&lost)]:
 print(name,len(v[x]),'distinct fixed components',v[x].fixed.nunique())
s=read('p292/states.csv')
s=s[s.side=='L'].copy()
# |Cs| > |Cl| iff (Cs+Cl)(Cs-Cl) > 0
s['dominance']=(s.u11-s.u00)*(s.u10-s.u01)>0
assert s.dominance.eq((s.u10-s.u00+s.u11-s.u01).abs()>(s.u01-s.u00+s.u11-s.u10).abs()+2e-9).all()
assert s.groupby(['id','temp']).model.nunique().eq(3).all()
print('Solid contribution larger',s.groupby('model').dominance.sum().to_dict())
dom=s.groupby(['id','temp']).dominance.all()
assert len(dom)==218 and sum(dom)==201
h=read('p292/stress.csv').groupby(['id','temp']).robust.all()
assert len(h)==218 and h.sum()==120
print('Attribution',len(dom),dom.sum(),h.sum())
w['adv']=np.where(w.lowerScore==100,w.obs.abs(),np.where(w.lowerScore==0,-w.obs.abs(),0))
a=w.pivot_table(index=['id','fixed'],columns='zone_all',values='adv',aggfunc='mean')[['between','above']].dropna()
assert len(a)==669 and (a.between>a.above+1e-9).sum()==563
t=w[w.id.isin(a.index.get_level_values('id')) & w.zone_all.eq('above')].copy()
tie=t.obs.abs()<=1e-9
assert len(t)==2734 and tie.sum()==2180
print('Upper regime: exact zeros, ties within 1e-9, largest tied numerical difference', (t.obs==0).sum(),tie.sum(),t.obs[tie].abs().max())
b=w[w.obs.abs()>1e-9].pivot_table(index=['id','fixed'],columns='zone_all',values='adv',aggfunc='mean')[['between','above']].dropna()
assert len(b)==154 and np.allclose(b.mean(),[0.058,-0.049],atol=0.0005)
print('Retaining non-ties only and rematching',len(b),b.mean().to_dict())
assert len(t[t.obs.abs()>=.05])<=388
total=w[w.zone_all.eq('above')]
assert len(total)==4066 and (total.obs.abs()>=.05).sum()==388
print('Within pair temperature',len(a),a.mean().to_dict(),a.groupby(level=1).mean().mean().to_dict())
c=read('p310/contrasts.csv');de=read('p312/descriptors.csv').set_index('id')
K=['idB','idC','doiB','doiC','T','P','method']
d=np.log(1.1/.9)
assert c.groupby(K).sol.nunique().min()>=2
assert c.groupby(K).S.nunique().max()==1
g=c.assign(plus=(c.r-c.hi>d),minus=(c.lo-c.r>d),resolved=c.lo*c.hi>0).groupby(K)
agg=g.agg(plus=('plus','any'),minus=('minus','any'),resolved=('resolved','all'),low=('r','min'),high=('r','max')).reset_index()
sel=agg[agg.plus&agg.minus&agg.resolved]
same=sel[(sel.low>d)|(sel.high< -d)]
rev=sel[(sel.low< -d)&(sel.high>d)]
npairs=lambda a:a[K[:2]].drop_duplicates().shape[0]
assert (len(c),len(agg),npairs(agg),len(sel),npairs(sel),len(same),npairs(same),len(rev))==(55464,10131,1434,169,39,65,12,79)
print('Ratios, groups, pairs, switches, switch pairs, preserved groups, preserved pairs',len(c),len(agg),npairs(agg),len(sel),npairs(sel),len(same),npairs(same))
ss=set(sel.idB)|set(sel.idC);ds=set(sel.doiB)|set(sel.doiC)
un=c[~(c.idB.isin(ss)|c.idC.isin(ss)|c.doiB.isin(ds)|c.doiC.isin(ds))].copy()
un['name']=un.sol.map(de.name)
u=un.pivot(index=K,columns='name',values='r').reset_index()
for alc in ['ethanol','methanol']:
 z=u.dropna(subset=[alc,'ethyl acetate','methyl acetate']).copy()
 t=np.sign(z.idB.map(de.hbd)-z.idC.map(de.hbd))
 z['toE']=t*(z['ethyl acetate']-z[alc])
 z['toM']=t*(z['methyl acetate']-z[alc])
 z['ester']=t*(z['ethyl acetate']-z['methyl acetate'])
 assert np.allclose(z.toE-z.ester,z.toM)
 z=z[t!=0]
 j=z.groupby(K[:4])[['toE','toM','ester']].median().groupby(level=[0,1]).median()
 print(alc,len(z),len(j),len(set(z.idB)|set(z.idC)),len(set(z.doiB)|set(z.doiC)))
 print('Positive shifts to EA, MA; ester-only', (j>0).sum().to_dict(), 'medians', j.median().to_dict(),'both positive', (j[['toE','toM']].min(axis=1)>0).sum(), 'both bounded', (j[['toE','toM']].min(axis=1)>2*d).sum())
 assert ((j>0).sum().tolist(),(j[['toE','toM']].min(axis=1)>0).sum(),(j[['toE','toM']].min(axis=1)>2*d).sum())==(([95,93,62],85,69) if alc=='ethanol' else ([60,61,35],58,50))
 print('cross',pd.crosstab(j.toE>0,j.ester>0).values.tolist())
 check=read('p312/paired_controls.csv')
 check=check[(check.alcohol==alc)&(check.cohort=='exclude39')].set_index(K[:2]).sort_index()
 assert np.allclose(j,check[['from_alcohol','alcohol_to_methyl_acetate','from_ester']])
 print('checks passed')
