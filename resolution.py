"""P321 companion check. Run from the extracted supplement, with the versions in requirements.txt.
Replays the registered middle-temperature selection and diagnoses loss of sign resolution.
Reads derived values only. No Monte Carlo, refitting or new experimental observations.
"""
from pathlib import Path
import pandas as pd
import numpy as np
import sys
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
out=Path(__file__).resolve().parent
def read(f):return pd.read_csv(base/f)
eps=1e-9
def sign(l,h):return np.where(l>eps,1,np.where(h< -eps,-1,0))
def classify(r0,r1,s0,s1):
 covered=r0.notna()&r1.notna()&s0.notna()&s1.notna()
 assert ((r0[covered]<=r1[covered])&(s0[covered]<=s1[covered])).all()
 x=sign(s0,s1)
 y=sign(r0,r1)
 z=sign(r0-s1,r1-s0)
 return np.select([~covered,x==0,z==0,x==z,x==y,y==0],
  ['outside','solid_unclear','liquid_unclear','reinforced','partial','opposed_rank_unclear'],'reversed')
a=read('p315/representatives.csv')
allb=read('p314/contrasts.csv').query('panel=="B"').merge(read('p315/brackets.csv'),on=['id','temp'],validate='one_to_one').sort_values(['id','temp'])
assert len(allb)==631
g=allb.groupby('id')
mid=allb[g.cumcount().eq((g.temp.transform('size')-1)//2)]
assert sorted(zip(mid.id,mid.temp))==sorted(zip(a.id,a.temp)) and len(a)==78
def check(x):
 p=x[['id','temp','fixed','doi1','doi2']].copy()
 p['nominal']=classify(x.r,x.r,x.S,x.S)
 p['linear']=classify(x.rmin,x.rmax,x.Smin,x.Smax)
 p['bracket']=classify(x.min2,x.max2,x.Smin,x.Smax)
 p['full']=classify(x.min2,x.max2,x.Smin-x.cp,x.Smax+x.cp)
 return p
m=check(a);w=check(allb)
m['strict']=a.strict
for key in ['nominal','linear','bracket','full']:print('assigned',key,m[key].value_counts().to_dict())
valid=m.full!='outside'
sel=m.full=='partial'
assert len(m[sel])==9 and valid.sum()==61
assert set(m[sel].id)==set(read('Fig4C.csv').query('partial').id)
print('restricted',m[m.strict].full.value_counts().to_dict())
print('9 observations',m[sel].fixed.nunique(),len(set(m[sel].doi1)|set(m[sel].doi2)),sum(a[sel].filled))
print('all temperatures',w.full.value_counts().to_dict())
print('coverage among 9',pd.crosstab(w[w.id.isin(m[sel].id)].id,w.full).to_string())
m['n_temp']=m.id.map(w.groupby('id').size())
m['n_partial']=m.id.map(w.full.eq('partial').groupby(w.id).sum())
assert m.full.value_counts().to_dict()==dict(outside=17,solid_unclear=20,liquid_unclear=29,opposed_rank_unclear=3,partial=9)
assert m[m.strict].full.value_counts().to_dict()==dict(outside=3,liquid_unclear=12,opposed_rank_unclear=1,partial=1)
assert m.n_temp.sum()==len(w)==631 and m.n_partial.sum()==61
assert (m.loc[sel,'n_partial']>=2).sum()==8
m.to_csv(out/'resolution_assigned.csv',index=False,lineterminator='\n')
e=read('p319/acid_branch.csv')
# Check the three minimum fusion temperatures against the actual source code.
import ast
tree=ast.parse((base/'independent_checks.py').read_text('utf8'))
fus=next(ast.literal_eval(z.value) for z in tree.body if isinstance(z,ast.Assign) and getattr(z.targets[0],'id',None)=='fus')
low={k:min(m for m,h in vals) for k,vals in fus.items()}
e['minTm']=np.minimum(e.B.map(low),e.C.map(low))
e['same11']=e.temp_C+274.15<e.minTm-2
e['admissible']=e.temp_C+274.15<e.minTm-2*e.fusion.eq('stress')
e['result']=classify(e.rmin,e.rmax,e.Smin,e.Smax)
e['r_sign']=sign(e.rmin,e.rmax)
e['S_sign']=sign(e.Smin,e.Smax)
e['q_sign']=sign(e.qmin,e.qmax)
assert np.allclose(e.rmin-e.Smax,e.qmin) and np.allclose(e.rmax-e.Smin,e.qmax)
assert e.result.eq('partial').equals(e.direction.eq('partial'))
assert e[['B','C','temp_C']].drop_duplicates().shape[0]==20
for key,v in e.groupby(['crossing','fusion'],sort=False):
 print('external',key,v.result.value_counts().to_dict(),v[v.same11].result.value_counts().to_dict())
s=e[e.fusion.eq('stress')]
assert (s.S_sign!=0).all() and (s.q_sign==0).all() and (s.S_sign==s.r_sign).sum()==16
assert s.same11.sum()==11
print('by pair',s.groupby(['B','C']).agg(n=('B','size'),eligible=('same11','sum'),r=('r_sign',lambda x:(x!=0).sum())).to_string())
print('r sign, same 11',sum(s[s.same11].r_sign!=0))
# Separately fix one uncertainty source at the nominal interpolated reference.
u=s[['B','C','temp_C','same11','rmin','rmax','Smin','Smax']].merge(e[(e.crossing=='linear')&(e.fusion=='point')][['B','C','temp_C','rmin','Smin']].rename(columns={'rmin':'r','Smin':'S'}),on=['B','C','temp_C'],validate='one_to_one')
for code,r0,r1,s0,s1 in [('bracket_only',u.rmin,u.rmax,u.S,u.S),('fusion_only',u.r,u.r,u.Smin,u.Smax),('both',u.rmin,u.rmax,u.Smin,u.Smax)]:
 u[code]=classify(r0,r1,s0,s1)
 print(code,u[code].value_counts().to_dict(),u[u.same11][code].value_counts().to_dict())
u.to_csv(out/'resolution_acids.csv',index=False,lineterminator='\n')
# Do not pool temperatures across experiments for a frequency estimate.
for k in sorted(m.loc[sel,'fixed'].unique()):assert m[sel & (m.fixed!=k)].shape[0]>0
assert (s[s.same11].r_sign!=0).sum()==10
assert [sum(u[u.same11][z]=='partial') for z in ['bracket_only','fusion_only','both']]==[5,0,0]
print('Resolution checks passed')
