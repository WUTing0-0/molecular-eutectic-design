"""Usage: python build.py audit.csv F1_fusion.csv windows.csv martins.txt output-directory
martins.txt = space-normalized text of pages S14-S16 of 10.1021/acssuschemeng.8b01203.s001.
Requires the project source inputs and authorized access to original tables. No fitted curves."""
import sys,re,itertools,json
from pathlib import Path
import numpy as np,pandas as pd
from math import log
from functools import lru_cache
aa,ff,ww,pp,oo=sys.argv[1:]
out=Path(oo);out.mkdir(exist_ok=True)
a=pd.read_csv(aa)
f=pd.read_csv(ff).set_index('key')
w=pd.read_csv(ww)
T9=[-10,0,10,20,25,30,40,50,60]
R=8.314462618
m='10.1021/acssuschemeng.8b01203'
d=a[~a.envelope & a.eligible].copy()
s=Path(pp).read_text('utf8').replace('S15 ','').replace('S16 ','')
ext=[]
def key(k):return next(i for i in f.index if i.startswith(k))
M,Y=key('NOOLISFMXDJSKH-KXUCPTDWSA-N'),key('MGSRCZKZVOBKFT')
ac=[key(t) for t in ['WWZKQHOCKIZLMA','GHVNFZ','POULHZ','TUNFSR','IPCSVZ','QIQXTH']]
checks=[]
for i,part in enumerate(s.split('Monocarboxylix Acid (2)')[1:3]):
 fixed=[M,Y][i]
 pieces=re.split(r'(?:Caprylic|Capric|Lauric|Myristic|Palmitic|Stearic) Acid ',part.split('aStandard')[0])[1:]
 for j,sub in enumerate(pieces[:6]):
  J=ac[j]
  pts=np.array(re.findall(r'\b(?:[01]\.\d{2}|1) \d{3}\.\d{2} \d\.\d{2}\b',sub))
  pts=np.array([[float(x) for x in q.split()[:2]] for q in pts])
  subd=d[(d.source==m)&d.A.isin([fixed,J])&d.B.isin([fixed,J])]
  for x,t in pts:
   if x in (0,1):ext.append(dict(source=m,A=fixed,B=J,xA=1-x,observed_K=t,branch='A' if x==0 else 'B'))
   else:
    match=subd[np.isclose(np.where(subd.A==J,subd.xA,1-subd.xA),x,atol=.00001)&np.isclose(subd.observed_K,t,atol=.0001)]
    if len(match)!=1:print('unmatched',i,j,x,t)
    else:checks.append(match.iloc[0].record)
print('source check',len(set(checks)),len(ext),len(d))
assert len(set(checks))==116 and len(ext)==24
def curves(z,branch):
 u=z.copy()
 u['solid']=np.where(u.branch=='A',u.A,u.B) if branch else u.tags.fillna('?')
 rev=u.assign(A=u.B,B=u.A,xA=1-u.xA)
 u=pd.concat([u,rev]);u.xA=u.xA.round(9)
 cols=['A','B','source','xA']+(['solid'] if branch else [])
 u=u.groupby(cols,as_index=False).agg(Tk=('observed_K','mean'),tag=('solid',lambda x:next(iter(x)) if len(set(x))==1 else '?'),ok=('eligible','all'))
 data={}
 for (A,J,src),g in u.groupby(['A','B','source']):
  x,y,tag,ok=g.xA.values,g.Tk.values,g.tag.values,g.ok.values
  if branch:
   b,c=tag==J,tag==A
   if min(b.sum(),c.sum())<2 or max(x[b])>=min(x[c]) or any(np.diff(y[b])>=0) or any(np.diff(y[c])<=0):continue
   data[A,J,src]=((x[b][::-1],y[b][::-1]),(x[c],y[c]))
  else:data[A,J,src]=(x,y,tag,ok)
 return data
def panel(dat,branch,pairs,name):
 @lru_cache(None)
 def cut(A,J,src,t):
  g=dat.get((A,J,src))
  if g is None:return
  T=t+273.15
  if branch:
   if not all(y[0]<T<y[-1] for x,y in g):return
   return tuple(np.interp(T,y,x) for x,y in g)+(True,True)
  x,y,tag,ok=g
  ii=np.where(y<=T)[0]
  if len(ii)==0 or ii[0]==0 or ii[-1]==len(x)-1 or ii[-1]-ii[0]+1!=len(ii) or min(y)>=T:return
  i,j=ii[0],ii[-1]
  def at(k,h):return x[k]+(T-y[k])*(x[h]-x[k])/(y[h]-y[k])
  ix=[i-1,i,j,j+1]
  return at(i,i-1),at(j,j+1),list(tag[ix])==[J,J,A,A],all(ok[ix])
 rows=[]
 for idx,A,B,C,u,v,l,h in pairs:
  if not all(k in f.index for k in (A,B,C)):continue
  mt=min(f.at[k,'tm'] for k in (A,B,C))
  def measure(t):
   b,c=cut(A,B,u,t),cut(A,C,v,t)
   if b and c and min(b[0],c[0])>l+1e-9 and max(b[1],c[1])<h-1e-9:return (*b[:2],*c[:2],b[2] and c[2],b[3] and c[3])
  for t in range(-10,61):
   T=t+273.15
   if T>=mt:continue
   vals=measure(t)
   if not vals:continue
   L0,R0,L1,R1,tag,ok=vals
   low,high=measure(t-1),measure(t+1)
   stable=bool(low and high and low[-1] and high[-1] and T+1<mt-2)
   if stable:
    rlo=log((1-low[2])/(1-high[0]));rhi=log((1-high[2])/(1-low[0]))
   else:rlo=rhi=np.nan
   def b(J,k=0):
    tm,H,th=f.loc[J,['tm','H','thermal']]
    return -H*(1+k*.1)/R*(1/T-1/(tm+2*k))-sum(z['H_Jmol']/R*max(0,1/T-1/z['T_K']) for z in json.loads(th).get('transitions',[]))
   r=log((1-L1)/(1-L0));S=b(C)-b(B)
   cp=sum(50/R*(v-1-log(v)) for v in [(f.at[k,'tm']+2)/T for k in (B,C)])
   rows.append(dict(panel=name,id=idx,fixed=A,B=B,C=C,doi1=u,doi2=v,temp=t,dL=L1-L0,dR=R1-R0,r=r,S=S,q=r-S,logA=log(R0/R1),rmin=rlo,rmax=rhi,Smin=b(C,1)-b(B,-1),Smax=b(C,-1)-b(B,1),cp=cp,tag=tag,ok=ok,filled=any(f.at[k,c] for k in (B,C) for c in ('flagT','flagH'))))
 df=pd.DataFrame(rows)
 print(name,'systems',len(dat)//2,'rows',len(df),'ids',df.id.nunique())
 return df
pairs=list(w.drop_duplicates('id')[['id','fixed','B','C','doi1','doi2','l','r']].itertuples(index=False,name=None))
e=panel(curves(a[a.envelope],False),False,pairs,'E')
orig=e[e.temp.isin(T9)]
q=w[w.both].merge(orig,on=['id','temp'])
print('reconstructed',len(orig),len(q),max(abs(q.dL_x-q.dL_y)),max(abs(q.dR_x-q.dR_y)))
assert len(q)==len(orig)==93 and np.allclose(q.dL_x,q.dL_y) and np.allclose(q.dR_x,q.dR_y)
def extra(z,name):
 dat=curves(z,True)
 P=[(i,A,B,C,u,v,0,1) for i,((A,B,u),(D,C,v)) in enumerate(itertools.combinations(sorted(dat),2)) if A==D and B!=C]
 return panel(dat,True,P,name)
g=extra(d,'B0')
b=extra(pd.concat([d,pd.DataFrame(ext)],ignore_index=True),'B')
pd.concat([e,b,g],ignore_index=True).to_csv(out/'contrasts.csv',index=False,float_format='%.12g')
