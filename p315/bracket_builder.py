"""Optional source reconstruction. Supply audit.csv, F1_fusion.csv, normalized text of Martins et al. Tables S1/S2, p314/contrasts.csv and destination CSV. Source tables are not distributed."""
from pathlib import Path
import pandas as pd,numpy as np,sys,json,re,itertools
from math import log
aa,ff,mm,cc,dest=sys.argv[1:]
a=pd.read_csv(aa);a=a[(~a.envelope)&a.eligible].copy()
f=pd.read_csv(ff).set_index('key')
x=pd.read_csv(cc).query('panel=="B"')
m='10.1021/acssuschemeng.8b01203'
d={}
for t in a.itertuples():
 for k,j,p in ((t.A,t.B,t.xA),(t.B,t.A,1-t.xA)):
  side='R' if getattr(t,t.branch)==k else 'L'
  d.setdefault((k,j,t.source,side),{}).setdefault(round(p,9),[]).append(t.observed_K)
# Rejoin each pure endpoint to its own reported system using only the internal observations.
found=0
for sec in Path(mm).read_text('utf8').replace('S15 ','').replace('S16 ','').split('Monocarboxylix Acid (2)')[1:3]:
 for sub in re.split(r'(?:Caprylic|Capric|Lauric|Myristic|Palmitic|Stearic) Acid ',sec.split('aStandard')[0])[1:7]:
  t=[tuple(map(float,i))for i in re.findall(r'\b([01]\.\d{2}|1) (\d{3}\.\d{2}) \d\.\d{2}\b',sub)]
  ids=set()
  for h,temp in t:
   if h in (0.,1.):continue
   g=a[(a.source==m)&np.isclose(a.observed_K,temp,atol=1e-6,rtol=0)]
   opts=set()
   for z in g.itertuples():
    if np.isclose(z.xA,h):opts.add((z.A,z.B))
    if np.isclose(z.xA,1-h):opts.add((z.B,z.A))
   assert opts
   ids=opts if not ids else ids&opts
   found+=1
  assert len(ids)==1
  k,j=ids.pop()
  for h,temp in t:
   if h not in (0.,1.):continue
   d[k,j,m,'L' if h==0 else 'R'][h]=[temp]
   d[j,k,m,'R' if h==0 else 'L'][1-h]=[temp]
assert found==116
R=8.314462618
def ref(k,T,dh=0,dt=0):
 r=f.loc[k]
 tr=json.loads(r.thermal).get('transitions',[])
 return (r.H*(1+dh)*(1/(r.tm+dt)-1/T)-sum(l['H_Jmol']*max(1/T-1/l['T_K'],0.) for l in tr))/R
def bracket(k,j,u,s,T):
 v=d[k,j,u,s]
 a,b=map(np.asarray,zip(*sorted((np.mean(t),p) for p,t in v.items())))
 assert len(a)>=2 and np.all(np.diff(b)*(1 if s=='R' else -1)>0)
 assert a[0]<T<a[-1]
 def span(err):
  if T-err<=a[0] or T+err>=a[-1]:return (np.nan,)*2
  l=np.searchsorted(a,T-err,side='right')-1
  h=np.searchsorted(a,T+err,side='left')
  return min(b[l],b[h]),max(b[l],b[h])
 return np.interp(T,a,b),span(0),span(1),np.interp(T-1,a,b),np.interp(T+1,a,b)
def ratio(C,B):
 return log((1-C)/(1-B))
def output(r):
 T=r.temp+273.15
 k=r.fixed
 L0,R0,L1,R1=[bracket(k,j,u,s,T)for j,u in [(r.B,r.doi1),(r.C,r.doi2)]for s in 'LR']
 assert np.allclose([L1[0]-L0[0],R1[0]-R0[0],log(R0[0]/R1[0]),ratio(L1[0],L0[0])],[r.dL,r.dR,r.logA,r.r],rtol=0,atol=1e-10)
 S=ref(r.C,T)-ref(r.B,T)
 assert abs(S-r.S)<1e-10
 ss=[ref(r.C,T,c,d)-ref(r.B,T,a,b) for a,b,c,d in itertools.product([-.1,.1],[-2,2],[-.1,.1],[-2,2])]
 if pd.notna(r.rmin):assert np.allclose([min(ss),max(ss)],[r.Smin,r.Smax],rtol=0,atol=1e-10)
 covered=all(np.isfinite(side[2]).all() for side in [L0,R0,L1,R1]) and T+1<min(f.loc[j].tm for j in [r.fixed,r.B,r.C])-2
 assert bool(covered)==bool(pd.notna(r.rmin)), (r.id,r.temp)
 if covered:
  assert np.allclose([ratio(L1[3],L0[4]),ratio(L1[4],L0[3])],[r.rmin,r.rmax],rtol=0,atol=1e-10)
  assert abs(sum(50/R*(v-1-log(v)) for v in [(f.loc[j].tm+2)/T for j in [r.B,r.C]])-r.cp)<1e-10
 data=dict(id=r.id,temp=r.temp)
 for ix in [1,2]:
  l,h=L1[ix]; a,b=L0[ix]
  data['min'+str(ix)]=ratio(h,a)
  data['max'+str(ix)]=ratio(l,b)
  if ix==2 and pd.isna(r.rmin):data['min2']=data['max2']=np.nan
 return data
y=pd.DataFrame(output(r) for r in x.itertuples())
y.to_csv(dest,index=False,float_format='%.13g')
print('Verified',len(y),'sets of limits, fusion and sign bounds')
