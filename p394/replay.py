from pathlib import Path
import os,pandas as p,numpy as n
os.chdir(Path(__file__).resolve().parent)
if not __debug__: raise RuntimeError('Run with assertions enabled')
d=p.read_csv('decisions.csv.gz',float_precision='round_trip')
assert len(d)==60336 and d.source.nunique()==138 and d.novel.sum()==46269 and d.extra.sum()==15408
assert (d.ideal!=d.obs).sum()==5853
assert ((~d.ideal)&d.obs).sum()==1254 and ((~d.ideal)&d.obs&d.full).sum()==338
assert ((d.ideal!=d.obs)&(d.full==d.obs)).sum()==3338
assert ((d.ideal==d.obs)&(d.full!=d.obs)).sum()==1628
d['w']=d.D2/n.where(d.ideal,3,1)

r=p.read_csv('transfer393.csv')
for _,row in r.iterrows():
 a=d if row.scope=='all' else d[d[row.scope]]
 s=a.sort_values([row.score,'score_random'])
 if row.method=='fixed':
  cut=d.loc[d.origin=='development',row.score].quantile(.2)
  assert n.isclose(cut,row.cut)
  z=s[s[row.score]<=cut]
 elif row.method=='batch':z=s.head(round(.2*len(s)))
 else:
  g=s.groupby('source' if row.method=='source' else 'group')
  z=s[g.cumcount()<(.2*g['source'].transform('size')).round()]
 assert len(z)==row['flags'] and (z.obs!=z.ideal).sum()==row.hits
 assert n.isclose((a.obs==a.full.where(a.index.isin(z.index),a.ideal)).mean(),row.acc)
 assert (z.ideal & ~z.obs).sum()==row.fp
 assert (~z.ideal & z.obs).sum()==row.fn
 assert (z.full!=z.obs).sum()==row.rem
 if row.method=='batch' and row.score=='w':
  t=a.assign(hit=a.index.isin(z.index)&(a.ideal!=a.obs),error=a.ideal!=a.obs).groupby('source')[['hit','error']].sum()
  b=n.random.default_rng(393).multinomial(len(t),[1/len(t)]*len(t),4000)@t.values
  assert n.allclose(n.quantile(b[:,0]/b[:,1],[.025,.975]),[row.lo,row.hi])
b=p.read_csv('bound.csv');assert len(b)==93 and (b.width>0).sum()==63 and b[b.width>0].loss.sum()==21
e=p.read_csv('endpoints.csv');s=p.read_csv('threshold.csv')
assert len(e)==114 and len(s)==38 and s['rank'].sum()==31
assert n.allclose(e.r_model,n.log((1-e.u11)/(1-e.u00)))
g=e.merge(s,on=['id','temp'])
assert ((g.r_model*g.r>0)&((g.r_model-g.S)*g.q<0)).groupby([g.id,g.temp]).all().sum()==8
print('24 allocation tests, 3 source bootstrap intervals and boundary checks passed')
