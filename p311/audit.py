"""Reconstruct key counts from the deposited tables. The project root contains the v1.8.0 p292/ and p306/ folders."""
import pandas as p, numpy as np
from pathlib import Path
r=Path(__file__).resolve().parents[1]

get=lambda f:p.read_csv(r/f)
w=get('p292/windows.csv')
k=['id','temp']
assert len(w)==13617 and w.id.nunique()==1513 and w.groupby("id").temp.nunique().eq(9).all()
a=get('p306/interior.csv').merge(w,on=k,validate='1:1')
D=a.R1-a.L1-a.R0+a.L0
M=(a.R1+a.L1-a.R0-a.L0)/2
print('geometry',np.max(abs(D-a.obs)),np.max(abs(M-a.dM)))
assert np.allclose(D,a.obs) and np.allclose(M,a.dM)
F=(a.R0-a.L0).where(D>0,a.R1-a.L1)
shared=np.maximum(0,np.minimum(a.R0,a.R1)-np.maximum(a.L0,a.L1))
lost=F-shared
assert np.allclose(lost,np.minimum(F,np.maximum(abs(M)-abs(D)/2,0)))
g=a.lowerScore==100
t=lost>1.e-9
print('93,nested,disjoint,lower wider,exclusions,lost >0.02',len(a),(~t).sum(),(shared==0).sum(),g.sum(),(g&t).sum(),(g&(lost>.02)).sum())
j=a[g&t].merge(get('shift_summary.csv').query('offset==1'),on=k,validate='1:1')
print('curves,retained,studies,robust',j.id.nunique(),j.fixed.nunique(),len(set(j.doi1)|set(j.doi2)),j.wider_lost.sum())
s=get('p292/states.csv')
f=s[s.side=='L'].copy()
v1=f.u10-f.u00;v2=f.u11-f.u01
v3=f.u01-f.u00;v4=f.u11-f.u10
f['Cs']=(v1+v2)/2;f['Cl']=(v3+v4)/2
assert np.allclose(f.Cs+f.Cl,f.u11-f.u00)
f['bigger']=abs(f.Cs)>abs(f.Cl)
f['bothpaths']=(v1.abs()>v4.abs())&(v2.abs()>v3.abs())
h=f.groupby(k)[['bigger','bothpaths']].all().join(get('p292/stress.csv').groupby(k).agg(all125=('robust','all'),missing=('missing','any')))
assert f.groupby(k).model.nunique().eq(3).all()
print('larger',f.groupby('model').bigger.sum().to_dict(),h.bigger.sum(),(h.bothpaths&h.bigger).sum(),h.all125.sum(),(h.bigger&h.missing).sum())
print('intersections',len(h.merge(a,on=k)),len(h.merge(j,on=k)),len(h.merge(j[j.wider_lost],on=k)),len(h[h.all125].merge(j[j.wider_lost],on=k)))
print('nominal + recovered crystal cases',h.shape)
w['adv']=abs(w.obs)*(w.lowerScore/50-1)
b=w[w.zone_all!='below'].groupby(['id','zone_all']).adv.mean().unstack().dropna()
print(len(b),b.mean().to_dict())
m=b.between-b.above;print('decline',m.mean(),sum(m>1e-9),sum(m< -1e-9),sum(m.abs()<=1e-9))
print('thresholded scores',w[w.obs.abs()>=.05].groupby('zone_all').lowerScore.agg(['size','mean']))
print('grid reduction',(1410015-870746)/1410015)
