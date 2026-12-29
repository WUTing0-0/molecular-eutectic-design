"""Run on derived rows only. Python 3, no third-party packages."""
from collections import Counter,defaultdict
from itertools import product
from pathlib import Path
from math import log,inf
import csv
def rows(name):
 with Path(__file__).with_name(name+'.csv').open(encoding='utf-8-sig') as f:
  return list(csv.DictReader(f))
def sign(a,b):return 1 if a>0 else -1 if b<0 else 0
def groups(v,keys):
 g=defaultdict(list)
 for r in v:g[tuple(r[k] for k in keys)].append(r)
 return g
def test(v,keys):
 g=groups(v,keys)
 w=[a for a in g.values() if len(a)>1]
 return len(w),sum(max(float(r['lo']) for r in a)>min(float(r['hi']) for r in a) for a in w),sum({1,-1}<=set(int(float(r['env'])) for r in a) for a in w)
q=rows('matched')
keys=['doi','soluteB','soluteC','T','P']
assert (len(q),len(groups(q,keys[:3])),len(groups(q,['doi'])),len(groups(q,['solvent'])))==(284,26,10,20)
for r in q:
 l,h,lo,hi,d,b=[float(r[k]) for k in ['stressSmin','stressSmax','lo','hi','r','solid']]
 assert int(r['env'])==sign(l,h)*sign(lo-h,hi-l)
 assert int(r['base'])==sign(b,b)*sign(d-b,d-b)
assert Counter(int(r['env']) for r in q)=={-1:120,1:13,0:151}
assert Counter(int(r['base']) for r in q)=={-1:177,1:107}
assert test(q,keys)==(44,34,5)
assert test([r for r in q if r['seen']=='False'],keys)==(40,30,5)
assert test([r for r in q if r['prior31']=='False'],keys)==(30,20,0)
print('S16',test(q,keys))
a=rows('acid298')
assert len(a)==266 and len(groups(a,['b','c']))==17 and len(groups(a,['cas']))==52
for r in a:
 l,h=float(r['s33Slo']),float(r['s33Shi'])
 d=log(1.33/.67)
 r['env']=sign(l,h)*sign(float(r['lo'])-d-h,float(r['hi'])+d-l)
assert Counter(r['env'] for r in a)=={0:237,1:10,-1:19}
assert [k for k,v in groups(a,['b','c']).items() if {-1,1}<={r['env'] for r in v}]==[('H','pOH')]
for v in ['print','archive']:
 a=rows(v)
 assert len(a)==42 and all(float(r['r'])<0 for r in a)
 assert all(max(float(r['lo']) for r in h)>min(float(r['hi']) for r in h) for h in groups(a,['T']).values())
 print(v,len(a),sum(float(r['hi'])<0 for r in a))
g=rows('activity')
assert len(g)==1701 and len(groups(g,['soluteB','soluteC']))==156
assert not set(groups(q,['soluteB','soluteC']))&set(groups(g,['soluteB','soluteC']))
for r in g:r['env']=sign(float(r['lo']),float(r['hi']))
assert test(g,keys)==(264,9,0)
for r in g:r['env']=sign(float(r['q']),float(r['q']))
assert test(g,keys)[2]==5
print('Dilute checks passed')
di=rows('diagrams')
a=[r for r in di if float(r['max'])>float(r['min']) and r['monotone']==r['unique']=='True']
assert len(di)==13 and len(a)==2
for r in a:
 l=float(r['L1'])-float(r['L0'])
 h=float(r['R1'])-float(r['R0'])
 assert abs(h-l-float(r['dW']))<1e-10
 print('S14',r['T'],round(l,4),round(h,4),round(h-l,4))
print('All checks passed')
