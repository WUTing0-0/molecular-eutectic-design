"""Summaries run from the project root. No source tables are needed for this replay."""
from pathlib import Path
import numpy as np,pandas as pd,itertools,sys
here=Path(__file__).resolve().parent
base=here.parent if len(sys.argv)==1 else Path(sys.argv[1])
x=pd.read_csv(here/'contrasts.csv')
t9=[-10,0,10,20,25,30,40,50,60]
assert np.allclose(x.r,x.S+x.q)
assert np.allclose(np.sign(x.dL),-np.sign(x.r))
def labels(z):
 z=z.copy()
 assert np.isfinite(z[['S','q']]).all().all()
 z['tie']=(abs(z.S)<=1e-9)|(abs(z.q)<=1e-9)
 z['rein']=(z.S*z.q>0)&~z.tie
 z['opposed']=(z.S*z.q<0)&~z.tie
 for col,s in [('offset',0),('bounds',1),('heat',2)]:
  lo=z.S if s==0 else z.Smin-(z.cp if s==2 else 0)
  hi=z.S if s==0 else z.Smax+(z.cp if s==2 else 0)
  z[col]=(lo*hi>0)&((z.rmin-hi)*(z.rmax-lo)>0)
 z['same']=z.doi1==z.doi2
 z['key']=z.fixed+' '+z.B.combine(z.C,min)+' '+z.B.combine(z.C,max)
 return z
x=labels(x)
assert not x.duplicated(['panel','id','temp']).any()
def med(z,cols=['panel','id']):
 g=z.sort_values('temp').groupby(cols)
 return g.obj[g.cumcount()==((g.transform('size')-1)//2)]
def report(n,z):
 print(n,'n,triples,rein,tie,offset,bound,cp,tag,same,input filled',len(z),z.key.nunique(),z.rein.sum(),z.tie.sum(),z.offset.sum(),z.bounds.sum(),z.heat.sum(),z.tag.sum(),z.same.sum(),z.filled.sum())
e=x[x.panel=='E'];b=x[x.panel=='B']
orig=e[e.temp.isin(t9)]
assert len(orig)==93
w=pd.read_csv(base/'p292/windows.csv')
v=pd.read_csv(base/'p306/interior.csv').merge(w,on=['id','temp']).merge(orig,on=['id','temp'])
assert len(v)==93 and np.allclose(v.dL,v.L1-v.L0) and np.allclose(v.dR,v.R1-v.R0)
for name,y in [('E9',orig),('E',e),('B0',x[x.panel=='B0']),('B',b)]:
 z=med(y)
 report(name+' all',y);report(name,z)
 report(' same',z[z.same]);report(' nonimputed',z[~z.filled]);report(' bounds',z[z.bounds]);report(' heat',z[z.heat])
 print('Study count',len(set(z.doi1)|set(z.doi2)))
print('E and B overlap',len(set(e.key)&set(b.key)))
m='10.1021/acssuschemeng.8b01203'
mart=b[(b.doi1==m)&b.same]
report('one study',med(mart))
s=pd.read_csv(base/'p292/states.csv')
o=s[s.side=='L'].merge(orig,on=['id','temp'])
cs=(o.u10-o.u00+o.u11-o.u01)/2
cl=o.u11-o.u00-cs
o['decidable']=(abs(cs)>1e-9)&(abs(cl)>1e-9)&~o.tie
assert o.decidable.sum()==113
o['match']=o.decidable&((cs*cl>0)==o.rein)
print('log vs composition classification',o.groupby('model').match.agg(['size','sum']).to_dict(),o.groupby(['id','temp']).match.all().sum())
# Four distinct liquidus curves. Fixed B,C,T and publication. Never compare two solvents from different papers here.
ds=[]
for (src,B,C,t),g in b[b.same].groupby(['doi1','B','C','temp']):
 for (_,a),(_,p) in itertools.combinations(g.sort_values('fixed').iterrows(),2):
  if a.fixed==p.fixed:continue
  assert abs(a.S-p.S)<1e-9
  ds.append(dict(doi=src,B=B,C=C,temp=t,A=a.fixed,D=p.fixed,dr=p.r-a.r,lo=p.rmin-a.rmax,hi=p.rmax-a.rmin,switch=(a.rein and p.opposed) or (a.opposed and p.rein)))
ds=pd.DataFrame(ds)
if len(ds):
 z=med(ds,['doi','A','D','B','C'])
 print('Four curves',len(ds),len(z),z.doi.value_counts().to_dict(),'switch',z.switch.sum(),'bracket',z.lo.notna().sum(),'sign retained',sum(z.lo*z.hi>0))
 print('all bracket',ds.lo.notna().sum(),'sign retained',sum(ds.lo*ds.hi>0))
 if __name__=='__main__':z.to_csv(here/'four_curves.csv',index=False)
med(x).to_csv(here/'middle.csv',index=False)

assert (len(e),e.id.nunique(),len(b),b.id.nunique())==(737,110,631,78)
assert np.all(x.rmin.dropna()<=x.rmax.dropna())
assert np.all((x.S>=x.Smin)&(x.S<=x.Smax))
assert len(set(e.key)&set(b.key))==2
assert (len(o),o.groupby(['id','temp']).match.all().sum())==(114,6)
z=med(b)
assert (sum(z.rein),sum(z.same),sum(z.bounds),sum(z.heat))==(17,25,21,16)
assert z.loc[z.bounds,'opposed'].all()

# Exclude entire studies mentioning peritectic transitions or competing xylenol solids.
flag='10.1016/j.molliq.2022.120582|10.1021/je060146z'
omit=z.doi1.str.contains(flag,regex=True)|z.doi2.str.contains(flag,regex=True)
report('omit two series',z[~omit])
report('same publication, unfilled, omit two series',z[z.same&~z.filled&~omit])
# A composition at a missing partner peak is bounded, never filled by a model.
g=pd.read_csv(here/'independent.csv')
for k,d in g.groupby('kind'):
 sameL=(d.refL*d.dLmin>0)&(d.refL*d.dLmax>0)
 sameR=d.refR*d.dR>0
 identifiable=(d.rlo-d.refS)*(d.rhi-d.refS)>0
 print('Independent',k,len(d),'matched L and R directions',sum(sameL),sum(sameR),'sign resolved at nominal fusion inputs',sum(identifiable))
 assert sameL.all()
 assert np.allclose(d.refr,d.refS+d.refq)
 if k=='chain':
  assert len(d)==4 and not sameR.any()
  assert np.allclose(d.rlo,d.rhi) and (d.rlo<d.refS).all()
  line=d[d.t==13].iloc[0]
  print('13 C: shift L, R, width',line.refL,line.refR,line.refR-line.refL,line.dLmin,line.dR,line.dR-line.dLmin)
 else:assert (d.rlo<d.rhi).all()
print('P313/P314 checks passed')
