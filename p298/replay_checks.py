from pathlib import Path
import numpy as np,pandas as pd
root=Path(__file__).resolve().parent
w=pd.read_csv(root/'comparisons.csv')
g=pd.read_csv(root/'boundaries.csv')
q=w[(w.obs.abs()>=.05)&w.zone_all.isin(['between','above'])]
z=q.groupby(['id','zone_all']).lowerScore.mean().unstack().dropna()
assert len(z)==75
for key in ['id','triplet']:
 x=q[q.id.isin(z.index)].groupby([key,'zone_all']).lowerScore.mean().unstack().dropna()
 print(key,len(x),x.mean().to_dict())
for k in ['id','fixed']:
 x=g.groupby(k)[['dom','robust']].mean()
 print(k,len(x),x.mean().to_dict())
b=w.dropna(subset=['u2'])
r=b.obs.abs()>=.05
def width(j):
 return np.maximum(0,np.minimum(b.r,b.sA)-np.maximum(b.l,1-j))
for label,delta in [('saturation',b.sC-b.sB),('width',width(b.sC)-width(b.sB))]:
 t=delta.abs()<=1e-8
 v=delta.mask(t,b.u2)
 score=50*(1+np.sign(b.obs*v.mask(v.abs()<=1e-8,0)))
 print(label,len(b),t.sum(),r.sum(),score[r].mean())
 assert t.sum()==(3458 if label=='saturation' else 8084)
print('disjoint gaps',w.gap.dropna().to_list())
offset=q[q.id.isin(z.index)].groupby('id').offset_K
for k,n in [(2,54),(5,36),(10,9)]:
    retained=((offset.min() < -k)&(offset.max()>=k)).sum()
    print('cutoff +/-',k,'K:',retained)
    assert retained==n
