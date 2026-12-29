"""v1.6.0. From derived tables to Sections S14/S18. Run in extension with Python 3, pandas and numpy."""
import numpy as np,pandas as pd,itertools
from pathlib import Path
def read(f):return pd.read_csv(Path(__file__).with_name(f+'.csv'))
x=read('data')
assert len(x)==5048 and len(set(x.doiB)|set(x.doiC))==96 and x.sol.nunique()==38
def check(z,h=.1,e=.1,c=50):
 z=z.copy()
 T=z['T']
 def b(j):
  bounds=[]
  for dm,dh,dc in itertools.product((-1,1),repeat=3):
   m=z['tm'+j]+dm*2
   bounds.append((1000*z['h'+j]*(1+dh*h)*(1/m-1/T)+dc*c*(m/T-1+np.log(T/m)))/8.314462618)
  return np.min(bounds,axis=0),np.max(bounds,axis=0)
 a,f=b('B');l,u=b('C')
 sl,sh=l-f,u-a
 r=z.r
 w=np.log((1+e)/(1-e))
 sig=lambda x,y:np.where(x>0,1,np.where(y<0,-1,0))
 z['mtest']=sig(sl,sh)*sig(r-w-sh,r+w-sl)
 if h==.1 and e==.1 and c==50:
  assert (z.mtest==z.m).all()
  assert np.allclose(r-w-sh,z.qlo) and np.allclose(r+w-sl,z.qhi)
 keys=['doiB','doiC','idB','idC','T'];g=z.groupby(keys)
 return ((g.size()>1).sum(),((g.r.max()-g.r.min())>2*w).sum(),(g.mtest.min()*g.mtest.max()<0).sum())
assert check(x)==(736,638,8)
assert check(x[~x.seen])==(732,605,8)
assert check(x[~x.prior])==(568,504,5)
assert check(x[~x.water])==(709,610,5)
assert check(x,e=.2)[2]==6 and check(x,c=0)[2]==27
assert x.m.value_counts().to_dict()=={0:3912,-1:947,1:189}
for a,b in [('addition',(195,161,3)),('position',(51,47,0)),('exchange',(490,430,5))]:assert check(x[x.edit==a])==b
t=read('scores');d=read('reverse_diagnosis');z=read('endpoint');q=read('regimes')
assert len(q)==1180 and q.rev.sum()==162 and (q.highN>=2).sum()==527 and q.highRev.sum()==21
assert (q.highRev|q.stress1).sum()==55 and q.same[q.highRev].sum()==2
for j,m in enumerate(['ideal','u2','hanna','sac']):
 g=t[t.model==m]
 assert len(g)==731 and g.obs.sum()==89
 assert (g.pred.sum(),g.hit.sum(),g.direction.sum(),round(g.mae.mean(),3))==[(12,6,10,.088),(40,16,40,.074),(60,14,34,.097),(31,17,26,.105)][j]
 if not j:continue
 b=d[d.model==m]
 assert len(b)==89
 assert (b.coldpass.sum(),b.hotpass.sum(),b.hit.sum())==[(64,32,16),(61,36,14),(62,32,17)][j-1]
 h=b[b.hotT>=b.tmhi]
 assert len(h)==31 and h.A.nunique()==13
 v=h.hot*np.sign(h.diff2)
 assert (sum(v>=.05-1e-10),sum(abs(v)<.05-1e-10),sum(v<=-.05+1e-10))==[(4,24,3),(5,21,5),(2,25,4)][j-1]
for j,m in enumerate(['observed','u2','hanna','sac']):
 a=z[z.above&(z.hot==1)&(z.model==m)]
 assert len(a)==31 and a.single.all() and a.both_low_clipped.all()
 assert round((a.WC-a.WB).abs().median(),3)==[.098,.010,.031,.024][j]
p=read('case1741').set_index('T')
assert np.allclose(p.loc[45,['delta','u2','hanna','sac']].to_numpy(),[-.088406,-.000504,-.011868,-.000320],atol=1e-6)
print('Verified S14, S18, Figures 4C (II, III), 5D and S8.')
