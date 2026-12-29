"""Optional reconstruction from the authorized project inputs. No raw data redistribution.
Usage: python branch_input.py audit.csv F1_fusion.csv martins.txt [out.csv] [p314/contrasts.csv]
See FOLLOWUP.md for versions and sources. Output gives derived log ratios only.
"""
import pandas as pd,numpy as np,json,sys,re,itertools,math
from pathlib import Path
from math import log
from functools import lru_cache
aa,ff,pp=sys.argv[1:4];out=Path(sys.argv[4]) if len(sys.argv)>4 else Path('single_inputs.csv')
a=pd.read_csv(aa);f=pd.read_csv(ff).set_index('key')
R=8.314462618
m='10.1021/acssuschemeng.8b01203'
d=a[~a.envelope & a.eligible].copy()
assert len(d)==1388 and d.branch.isin(['A','B']).all() and d.source.nunique()==17
# Restore only pure endpoints linked to the 116 established interior measurements.
s=Path(pp).read_text('utf8').replace('S15 ','').replace('S16 ','')
ext=[]
def key(k):
 opts=[i for i in f.index if i.startswith(k)]
 assert len(opts)==1
 return opts[0]
M,Y=key('NOOLISFMXDJSKH-KXUCPTDWSA-N'),key('MGSRCZKZVOBKFT')
ac=[key(t) for t in ['WWZKQHOCKIZLMA','GHVNFZ','POULHZ','TUNFSR','IPCSVZ','QIQXTH']]
checks=[]
for i,part in enumerate(s.split('Monocarboxylix Acid (2)')[1:3]):
 fixed=[M,Y][i]
 pieces=re.split(r'(?:Caprylic|Capric|Lauric|Myristic|Palmitic|Stearic) Acid ',part.split('aStandard')[0])[1:]
 for j,sub in enumerate(pieces[:6]):
  J=ac[j]
  pts=np.array(re.findall(r'\b(?:[01]\.\d{2}|1) \d{3}\.\d{2} \d\.\d{2}\b',sub))
  subd=d[(d.source==m)&d.A.isin([fixed,J])&d.B.isin([fixed,J])]
  for pt in pts:
   x,t=map(float,pt.split()[:2])
   if x in (0,1):ext.append(dict(source=m,A=fixed,B=J,xA=1-x,observed_K=t,branch='A' if x==0 else 'B'))
   else:
    match=subd[np.isclose(np.where(subd.A==J,subd.xA,1-subd.xA),x,atol=.00001)&np.isclose(subd.observed_K,t,atol=.0001)]
    assert len(match)==1
    checks.append(match.iloc[0].record)
assert len(set(checks))==116 and len(ext)==24
g=pd.concat([d,pd.DataFrame(ext)],ignore_index=True)
g['A0']=np.where(g.branch=='A',g.B,g.A)
g['J']=np.where(g.branch=='A',g.A,g.B)
g['frac']=np.where(g.branch=='A',g.xA,1-g.xA).round(9)
assert (g.A0!=g.J).all()
v={k:(z.index.to_numpy(),z.to_numpy()) for k,x in g.groupby(['source','A0','J']) for z in [x.groupby('frac').observed_K.mean().sort_index()]}
print('input',len(d),d.source.nunique(),len(ext),len(v))
usable={}
skip={}
for (doi,A,J),(x,y) in v.items():
 if len(x)<2 or min(x)<=0:skip[(doi,A,J)]='length';continue
 if not (np.diff(y)>0).all():skip[(doi,A,J)]='nonmonotone';continue
 if (doi,J,A) in v and 1-min(x)>min(v[doi,J,A][0])+1e-8:skip[(doi,A,J)]='overlap';continue
 assert A in f.index and J in f.index
 usable.setdefault((doi,A),{})[J]=(x,y)
print('omitted',pd.Series(skip,dtype='object').value_counts().to_dict())
@lru_cache(None)
def ref(J,t):
 r=f.loc[J];tm=r.tm;H=r.H
 tr=sum(v['H_Jmol']*max(1/t-1/v['T_K'],0.)for v in json.loads(r.thermal).get('transitions',[]))
 def b(dm,dh):return (-H*(1+dh)*(1/t-1/(tm+dm))-tr)/R
 v=[b(z,h)for z,h in itertools.product([-2,2],[-.10,.10])]
 e=(tm+2)/t
 return b(0,0),min(v),max(v),50*(e-1-log(e))/R
def cross(x,y,t):
 if not y[0]<t<y[-1]:return
 def lim(z):
  if t-z<=y[0] or t+z>=y[-1]:return (np.nan,)*2
  return x[np.searchsorted(y,t-z,side='right')-1],x[np.searchsorted(y,t+z,side='left')]
 return [np.interp(t,y,x),*lim(0),*lim(1),np.interp(t-1,y,x),np.interp(t+1,y,x)]
data=[];k=0
for (doi,A),z in sorted(usable.items()):
 for B,C in itertools.combinations(sorted(z),2):
  k+=1
  flagged=any(f.loc[J,'flagT'] or f.loc[J,'flagH']for J in (B,C))
  mt=min(f.loc[J,'tm'] for J in (A,B,C))
  for t in range(-10,61):
   T=t+273.15
   if T>=mt:continue
   y,x=cross(*z[B],T),cross(*z[C],T)
   if x is None or y is None:continue
   b,l,h,p=ref(B,T);c,ll,hh,ppp=ref(C,T)
   strict=(T+1<mt-2 and np.isfinite(x[3]) and np.isfinite(y[3]))
   def diff(i,j):return log(x[i]/y[j])
   outrow=[k,doi,A,B,C,t,flagged,diff(0,0),diff(1,2),diff(2,1),c-b,ll-h,hh-l,p+ppp]
   data.append(outrow+([diff(3,4),diff(4,3),diff(5,6),diff(6,5)] if strict else [np.nan]*4))
df=pd.DataFrame(data,columns='key doi fixed B C temp filled r min1 max1 S Smin Smax cp min2 max2 rmin rmax'.split())
print('candidate triplets',k,'overlap',df.key.nunique(),len(df),'with shifts',df.dropna().key.nunique(),len(df.dropna()))
df.to_csv(out,index=False,float_format='%.13g',lineterminator='\n')
if len(sys.argv)>5:
 a=pd.read_csv(sys.argv[5]).query("panel=='B'")
 rows=[]
 for r in a.itertuples():
  u=cross(*v[(r.doi1,r.B,r.fixed)],r.temp+273.15)
  w=cross(*v[(r.doi2,r.C,r.fixed)],r.temp+273.15)
  def ratio(i,j):return log(u[i]/w[j])
  rows.append([r.id,r.temp,ratio(0,0),ratio(1,2),ratio(2,1),ratio(3,4),ratio(4,3),ratio(5,6),ratio(6,5)])
 z=pd.DataFrame(rows,columns='id temp logA_nom logA_L0 logA_H0 logA_L logA_H logA_linL logA_linH'.split())
 assert len(z)==631 and np.allclose(z.logA_nom,a.logA,atol=1e-8,rtol=0)
 z.to_csv(out.with_name('fixed_inputs.csv'),index=False,float_format='%.13g',lineterminator='\n')
