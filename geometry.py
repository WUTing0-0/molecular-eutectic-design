"""Optional interpolation using source data, excluded from public redistribution.
python geometry.py points.csv keys.csv
points.csv columns curve (unique curve id), A, B (component keys), doi, x (mole fraction A), 观测K (observed liquidus in K).
keys.csv columns id, temp (Celsius), fixed, B, C, doi1, doi2, l, r (common support),
old and new (reference widths), both (interior boundaries flag), lowerScore (100 if lower melting wins),
Tm_B and Tm_C (K). Only run on the corresponding study population.
"""
import sys
import numpy as np,pandas as pd,itertools as it
s=pd.read_csv(sys.argv[1])
db={}
for _,g in s.groupby('curve'):
 a,b,doi=g.iloc[0][['A','B','doi']]
 g=g.sort_values('x')
 x,y=g.x.values,g['观测K'].values-273.15
 db[a,b,doi]=x,y
 db[b,a,doi]=1-x[::-1],y[::-1]
def intervals(row,j,shift):
 l=row.l;r=row.r
 x,t=db[row.fixed,[row.B,row.C][j],[row.doi1,row.doi2][j]]
 assert x[0]<l+1e-8 and x[-1]>r-1e-8
 z=np.r_[l,x[(x>l+1e-10)&(x<r-1e-10)],r]
 y=np.interp(z,x,t)-row.temp+shift
 y[np.abs(y)<1e-9]=0
 out=[]
 for a,b,u,v in zip(z,z[1:],y,y[1:]):
  if min(u,v)>0:continue
  if u>0:a=a+(b-a)*u/(u-v)
  if v>0:b=b-(b-a)*v/(v-u)
  if b-a<=1e-9:continue
  if out and abs(out[-1][-1]-a)<1e-9:out[-1][1]=b
  else:out.append([a,b])
 width=sum(b-a for a,b in out)
 return width, out[0] if len(out)==1 and out[0][0]>l+1e-8 and out[0][1]<r-1e-8 else None
w=pd.read_csv(sys.argv[2])
data=[]
for row in w.itertuples():
 a,x=intervals(row,0,0);b,y=intervals(row,1,0)
 data.append([row.id,row.temp,a-row.old,b-row.new,bool(x and y),row.both])
v=pd.DataFrame(data,columns=['id','temp','a','b','live','arch'])
print('Width discrepancy',v[['a','b']].abs().max().to_dict(),v.live.sum(),v.arch.sum(),(v.live!=v.arch).sum())
print(v[(v.a.abs()>1e-8)|(v.b.abs()>1e-8)].head(2))
out=[]
for row in w[w.both].itertuples():
 if row.lowerScore!=100:continue
 for delta in [0,0.5,1,2]:
  for i,j in it.product([-1,1],repeat=2):
   a,x=intervals(row,0,i*delta);b,y=intervals(row,1,j*delta)
   admissible=bool(x and y)
   gain=(b-a)*np.sign(row.Tm_B-row.Tm_C)
   lost=min(a,b)-max(0,min(x[1],y[1])-max(x[0],y[0])) if admissible else 0
   out.append([row.id,row.temp,delta,admissible,admissible and gain>1e-9,admissible and gain>1e-9 and lost>1e-9,admissible and gain>1e-9 and lost>.02])
u=pd.DataFrame(out,columns=['id','temp','offset','valid','wider','wider_lost','wider_lost_002'])
t=u.groupby(['id','temp','offset']).all().reset_index()
print(t.groupby('offset')[['valid','wider','wider_lost','wider_lost_002']].sum())
assert np.max(np.abs(v[['a','b']].values))<1e-8 and (v.live==v.arch).all()
t.to_csv('reconstructed_summary.csv',index=False)
