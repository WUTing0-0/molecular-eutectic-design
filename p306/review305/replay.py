"""High-temperature width contrasts, matched curves. Run alongside all_high.csv.gz with Python 3 (stdlib only)."""
from pathlib import Path
import csv,gzip,math,random,statistics as st
from collections import defaultdict
root=Path(__file__).resolve().parent
with gzip.open(root/'all_high.csv.gz','rt',encoding='utf8')as f:rows=list(csv.DictReader(f))
assert len(rows)==5982 and len({(r['id'],r['T'])for r in rows})==len(rows)
assert all(float(r['T'])>=float(r['hiTm'])-1e-8 for r in rows)
def score(rows):
 cols=['delta','u2','hanna','sac']
 pairs=defaultdict(list)
 for r in rows:pairs[r['A'],r['id']].append(tuple(abs(float(r[c]))for c in cols))
 def avg(v):return list(map(st.mean,zip(*v)))
 byA=defaultdict(list)
 for (a,i),v in pairs.items():byA[a].append(avg(v))
 m=avg(sum(byA.values(),[]));groups=[avg(v) for v in byA.values()]
 print('States, pairs, retained molecules:',len(rows),len(pairs),len(byA))
 print('Pair mean |delta W| obs U2 HANNA SAC:',*(round(x,6)for x in m))
 print('Equal A:',*(round(x,6)for x in avg(groups)))
 if len(rows)==5982:
  assert (len(pairs),len(byA))==(309,49)
  assert [round(x,4)for x in m]==[.0698,.0476,.0588,.0588]
  rng=random.Random(305)
  boot=[[],[],[]]
  for _ in range(10000):
   part=rng.choices(groups,k=len(groups))
   for j in range(3):boot[j].append(sum(a[0]-a[j+1] for a in part)/len(groups))
  for v in boot:
   q=st.quantiles(v,n=1000,method='inclusive')
   print('Equal-A observed minus predicted mean contrast 95% interval:',round(q[24],6),round(q[974],6))
score(rows)
score([r for r in rows if r['rev']=='False'])
score([r for r in rows if r['same']=='True'])
