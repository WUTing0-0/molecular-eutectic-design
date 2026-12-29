"""Recheck nested, partial and disjoint liquid intervals. Python 3, stdlib."""
import csv,math
from pathlib import Path
d=list(csv.DictReader((Path(__file__).resolve().parent.parent/'p292/windows.csv').open()))
q=[r for r in d if r['both']=='True']
assert len(q)==93 and len({r['id'] for r in q})==72
for r in q:
 w,m=map(float,(r['obs'],r['dM']))
 r['same_way']=abs(m)>abs(w)/2+1e-9
 assert r['same_way']==((m-w/2)*(m+w/2)>0)
 assert r['disjoint']!='True' or r['same_way']
a=[r for r in q if r['same_way']]
assert len(a)==39 and sum(r['disjoint']=='True' for r in a)==4
assert len({r['id'] for r in a})==31 and len({r['fixed'] for r in a})==15
assert sum(r['doi1']==r['doi2'] for r in q)==37 and sum(r['doi1']==r['doi2'] for r in a)==14
print('Interior comparisons, nonnested, disjoint',len(q),len(a),sum(r['disjoint']=='True' for r in a))
t=list(csv.DictReader((Path(__file__).resolve().parent/'interior.csv').open()))
assert len(t)==93
v={(r['id'],r['temp']):r for r in q}
for r in t:
 l,u,L,U=[float(r[k]) for k in ('L0','R0','L1','R1')]
 a=v.pop((r['id'],r['temp']))
 assert max(abs((L+U-l-u)/2-float(a['dM'])),abs(U-L-u+l-float(a['obs'])))<1e-9
 r['loss']=min(u-l,U-L)-max(0,min(u,U)-max(l,L))
 assert (r['loss']>1e-9)==a['same_way']
 assert (max(l,L)>min(u,U))==(a['disjoint']=='True')
assert not v
print('Width in narrower interval excluded by wider one')
for e,n in zip([1e-9,.01,.02,.05],[39,32,26,13]):
 m=[r for r in t if r['loss']>e]
 assert len(m)==n
 print(e,n,len({r['id'] for r in m}))
