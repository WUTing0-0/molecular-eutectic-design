"""Extract independent observations from Bergua Pena, Zaragoza, Tables 5.1, 5.2 and 5.5.
Supply the text-layer export of the dissertation. Write only derived displacements.
No modelled temperature, unobserved peak or repeated eutectic peak is a liquidus point."""
import pandas as pd,numpy as np,sys,re
from pathlib import Path
from math import log
t=Path(sys.argv[1]).read_text('utf8').split('\f')
sub=Path(sys.argv[2])
y=pd.read_csv(sub/'contrasts.csv')
m=y[(y.panel=='B')&(y.doi1==y.doi2)&y.doi1.str.contains('8b01203')]
def page(i):return ' '.join(t[i].split()).replace(',','.')
T=next(page(i) for i in range(138,141) if '0.1005' in page(i))
M=page(147)
E=next(page(i) for i in range(140,145) if '0.3257' in page(i))
def get(txt,pat):
 s=re.split(pat,txt,flags=re.I)[1]
 return {float(k):float(v)for k,v in re.findall(r'(?:^| )([01](?:\.\d{4})?) (\d{3}\.\d{1,2})\b',s.split('L-mentol:')[0].split('Timol:')[0].split('(–)')[0])}
mo,md=get(M,'octanoico '),get(M,'decanoico ')
to,td=get(T,'octanoico '),get(T,'decanoico ')
def side(d,T,l,h):
 points=sorted((v,k)for k,v in d.items() if l<=k<=h)
 a,b=zip(*points)
 if a[0]<T<a[-1]:return np.interp(T,a,b)
rows=[]
for pre,d,g,label in [('WWZ',mo,to,'TO'),('GHV',md,td,'TD')]:
 xe,te=map(float,re.findall(label+r' (0\.\d+) (\d+\.\d+)',E)[0])
 z=m[m.fixed.str.startswith(pre)&m.B.str.startswith('MGS')&m.C.str.startswith('NOO')]
 for r in z.itertuples():
  K=r.temp+273.15
  lm=side(d,K,0,.34 if pre=='WWZ' else .61)
  um=side(d,K,.56 if pre=='WWZ' else .66,1)
  lt=side(g,K,0,xe)
  xt=min(k for k in g if k>xe)
  if None in [lm,um,lt] or not (te<K<g[xt]):continue
  rows.append(dict(kind=label,t=r.temp,refL=r.dL,refR=r.dR,refS=r.S,refr=r.r,refq=r.q,dLmin=xe-um,dLmax=xt-um,dR=lt-lm,rlo=log(um/xt),rhi=log(um/xe)))
for r in m[m.fixed.str.startswith('NOO')&m.B.str.startswith('GHV')&m.C.str.startswith('WWZ')].itertuples():
 K=r.temp+273.15
 l0,h0=side(mo,K,0,.34),side(mo,K,.56,1)
 l1,h1=side(md,K,0,.61),side(md,K,.66,1)
 if None in [l0,h0,l1,h1]:continue
 a=log((1-l1)/(1-l0))
 rows.append(dict(kind='chain',t=r.temp,refL=-r.dL,refR=-r.dR,refS=-r.S,refr=-r.r,refq=-r.q,dLmin=l1-l0,dLmax=l1-l0,dR=h1-h0,rlo=a,rhi=a))
df=pd.DataFrame(rows)
print(df.round(3).to_string(index=False))
df.to_csv(sub/'independent.csv',index=False,float_format='%.12g')
