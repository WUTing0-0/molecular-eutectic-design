"""Verify derived contrasts in the companion files. Python 3, pandas and numpy."""
from pathlib import Path
import numpy as np,pandas as pd
root=Path(__file__).resolve().parent
def read(name):return pd.read_csv(root/name)
def audit(tag,value,expected):
 assert np.allclose(value,expected,atol=1e-6,rtol=0),(tag,value,expected)
 print('PASS',tag,value)
d=read('P168all.csv.gz')
assert not d.duplicated(['id','temp']).any()
audit('conditions, substitutions, isotherms',[len(d),d.id.nunique(),d.temp.nunique()],[13617,1513,9])
c=d[d.cross].copy()
c['gain']=c.obs*np.sign(c.T0-c.T1)
for th,r,w in [(.02,2455,2349),(.05,2257,2175),(.10,1967,1929)]:
 v=c[c.gain.abs()>=th-1e-10]
 audit('straddling, resolved, wider at '+str(th),[len(c),len(v),int((v.gain>0).sum())],[3823,r,w])
p=read('P182clip.csv.gz')
audit('ideal widths tied, reversals in ties, ties on full axis',[int((p['clip'].abs()<1e-8).sum()),int(((p['clip'].abs()<1e-8)&(p.gain<0)).sum()),int((p.whole.abs()<1e-8).sum())],[117,52,0])
g=d.dropna(subset='u2');h=g[g.obs.abs()>=.05-1e-10].copy()
tie=h.Sat.abs()<1e-8
def score(pred):
 return 50+50*np.sign(h.obs)*np.where(abs(pred)>1e-8,np.sign(pred),0)
i=score(h.Sat);u=score(h.u2);hy=score(h.Sat.where(~tie,h.u2))
audit('U2 pool, resolved, equal limits',[len(g),len(h),int(tie.sum())],[11322,3054,334])
audit('ideal, U2, selective',np.round([i.mean(),u.mean(),hy.mean()],2),[91.55,93.83,94.55])
for k in [tie,~tie]:print('n, ideal, U2, selective',sum(k),i[k].mean(),u[k].mean(),hy[k].mean())
a=read('P181abs.csv').query('mode=="direct"').dropna(subset=['pred0','pred1']).copy()
a['E']=abs((a.pred1-a.pred0)-a.obs_change)
audit('H,S,U roots',a.groupby('model').size().values,[580,413,157])
f=a[a.groupby(['A','B','C','temp']).model.transform('nunique')==3]
audit('matched MAE',f.groupby('model').E.mean().round(4).values,[.0559,.0547,.0500])
audit('ideal MAE',round(abs(f.ideal1-f.ideal0-f.obs_change).mean(),4),.0433)
n=a[a.family=='Nitrile']
assert np.all(n.obs_change<0) and np.all(n.pred0>n.pred1)
audit('nitrile solid dominance',(abs(n.solid)>abs(n.liquid)).groupby(n.model).sum().values,[30,30])
audit('strict sensitivity',read('P181stress.csv').groupby('model').strict.sum().values,[65,67])
o=read('P175offers.csv.gz').query('pool=="All"')
b=o.query('method=="C"').set_index(['a','T']).sort_index()
j=o.query('method=="U"').set_index(['a','T']).sort_index()
assert b.index.equals(j.index) and b.index.is_unique
k=b.known&j.known
audit('tasks, issued, assessed, intersection hits, matched U2 hits',[len(b),int(b.issue.sum()),int(k.sum()),int(b.validated[k].sum()),int(j.validated[k].sum())],[801,452,425,413,411])
audit('paired gains and losses',[int((k&b.validated&~j.validated).sum()),int((k&~b.validated&j.validated).sum())],[4,2])

for tag,mask in [('equal',tie),('distinct',~tie),('selective vs full',h.Sat.notna())]:
 diff=(u-i if tag!='selective vs full' else hy-u)[mask]
 x=diff.groupby(h.fixed).agg(['sum','size']).to_numpy()
 b=x[np.random.default_rng(184).integers(len(x),size=(5000,len(x)))].sum(1)
 print(tag,len(x),diff.mean(),np.percentile(b[:,0]/b[:,1],[2.5,97.5]))
