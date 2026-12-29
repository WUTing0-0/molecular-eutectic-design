"""External controls. Run from the repository root with numpy and pandas.
See p319/README.md for attribution, data boundaries and units.
"""
import numpy as np
import pandas as pd
import itertools as it
from pathlib import Path
out=Path(__file__).resolve().parent/'p319'
out.mkdir(exist_ok=True)
def write(rows,fields,name):
 d=pd.DataFrame(rows,columns=fields.split())
 d.to_csv(out/(name+'.csv'),index=False,lineterminator='\n',float_format='%.10g')
 return d
# Araya-Sibaja et al. (2019), DOI 10.3390/pharmaceutics11030112, CC BY 4.0.
# Approximate readings from Figs 3b,4b,5b, not authors' original numerical files.
# From either pure end, steps of 0.1 in LOV mole fraction, stopping at the
# indicated eutectic marker on the diagram grid (not the Tammann intercept).
acids={'BEN':[124,114,104.41],'SAL':[160,152,149,129,117.85],'CIN':[134,125,116.55]}
drug={'BEN':[173,172,163,157,152,143,120,114,104.41],
      'SAL':[174,172,165,159,153,143,117.85],
      'CIN':[173,167,163,159,155,151,149,137,116.55]}
# Paired (T in K, H in kJ/mol) listings, NIST Chemistry WebBook SRD69
# entries with a numeric T, including repeats. CIN assumes trans.
fus={'BEN':[(395.52,18.006),(395.52,18),(396.9,16.99),(394.4,17.3),(395.4,17.1),(395.5,17.99),(395,16.230),(395,17.320),(395,17.4)],
'SAL':[(431.8,24.60),(434.1,27.1),(432.5,23.05),(431.1,24.45),(431.8,24.6)],
'CIN':[(406.15,22.626),(406.1,22.21),(404.8,22.6),(406.2,22.63)]}
R=8.314462618
def b(T,m,h,c=0):
 return (-1000*h*(1/T-1/m)+c*(m/T-1+np.log(T/m)))/R
def pref(a,t,level):
 T=t+273.15
 if level=='point':return [b(T,*fus[a][0])]
 if level=='listed':return [b(T,m,h) for m,h in fus[a]]
 if level=='heat':return [b(T,m,h,c) for m,h in fus[a] for c in [-50,50]]
 if level=='stress':
  return [b(T,m+dm,h*fac,c) for (m,h),dm,fac,c in it.product(fus[a],[-2,2],[.9,1.1],[-50,50])]
def fractions(a,t,side,mode):
 # partner-rich liquidus, or common LOV-rich branch, ordered from pure end
 y=(acids if side=='acid' else drug)[a]
 assert np.all(np.diff(y)<0)
 x=np.arange(len(y))*.1
 if mode=='intercept':
  xe={'BEN':.19,'SAL':.40,'CIN':.14}[a]
  x[-1]=xe if side=='acid' else 1-xe
 if mode in ('linear','intercept'):
  if not y[-1]<=t<=y[0]:return None
  f=np.interp(t,y[::-1],x[::-1])
  return [1-f,1-f]
 # independent +/-1 K vertical offsets, full interval between adjacent markers
 if t-1<y[-1] or t+1>y[0]:return None
 k=[i for i in range(len(y)-1) if y[i]+1>=t and y[i+1]-1<=t]
 return [1-x[max(k)+1],1-x[min(k)]]
def classify(r,s,q):
 if s[0]>0 and q[1]<0:return 'partial' if r[0]>0 else 'reversed' if r[1]<0 else 'opposed'
 if s[1]<0 and q[0]>0:return 'partial' if r[1]<0 else 'reversed' if r[0]>0 else 'opposed'
 if (s[0]>0 and q[0]>0) or (s[1]<0 and q[1]<0):return 'reinforced'
 return 'unresolved'
rows=[]
for a,c in it.combinations(acids,2):
 for t in range(100,176):
  # all integer temperatures at least 1 K above the two eutectic readings,
  # at least 1 K below the lower of the two nominal fusion temperatures
  if t-1<=max(acids[a][-1],acids[c][-1]) or t+1>=min(fus[a][0][0],fus[c][0][0])-273.15:continue
  for mode,level in [('linear','point'),('linear','listed'),('intercept','listed'),('bracket','listed'),('bracket','heat'),('bracket','stress')]:
   x,y=fractions(a,t,'acid',mode),fractions(c,t,'acid',mode)
   if x is None or y is None:continue
   r=[np.log(y[0]/x[1]),np.log(y[1]/x[0])]
   f,g=pref(a,t,level),pref(c,t,level)
   S=[min(g)-max(f),max(g)-min(f)]
   q=[r[0]-S[1],r[1]-S[0]]
   # At the opposite boundary ln gamma(LOV,c)/gamma(LOV,a) = ln x(LOV,a)/x(LOV,c)
   u,v=fractions(a,t,'drug',mode),fractions(c,t,'drug',mode)
   h=[np.log(u[0]/v[1]),np.log(u[1]/v[0])]
   rows.append((a,c,t,mode,level,*r,*S,*q,classify(r,S,q),*h))
d=write(rows,'B C temp_C crossing fusion rmin rmax Smin Smax qmin qmax direction dlnGammaLOVmin dlnGammaLOVmax','acid_branch')
print(d.groupby(['B','C','crossing','fusion','direction']).size())
print(d[d.temp_C==120].round(4).to_string(index=False))
# Ganbavale et al. (2014), DOI 10.5194/acp-14-9993-2014, CC BY 3.0.
# Adapted from Tables 2,3,5,6. Include only rows needed to interpolate
# the common domain. x is organic mole fraction. No cooling points.
ice={
'sorbitol':([.01103,.02422,.04077,.06174,.08948,.12867],[272.19,270.63,268.68,265.94,261.84,255.75]),
'resorcinol':([.01818,.03956,.06567,.09848],[271.98,270.67,268.84,267.15]),
'glycolic':([.02549,.05612,.09191,.13601],[270.54,267.46,262.99,258.56]),
'pyruvic':([.02223,.04879,.08090,.12026],[270.76,267.06,261.65,253.58]),
'sucrose':([.01040,.01624,.02303,.03056,.03937,.04870,.06064,.07317],[272.,271.34,270.35,269.08,267.75,265.75,263.15,260.95]),
'methoxyacetic':([.0218,.04757,.07904,.11765,.16709,.22937],[271.48,268.98,265.95,262.64,257.67,251.31]),
'carbitol':([.01463,.03245,.05412,.08215],[272.03,269.16,265.18,259.56])}
bulk={
'sorbitol':(ice['sorbitol'][0],[.981,.956,.934,.898,.834,.752]),
'resorcinol':(ice['resorcinol'][0],[.985,.950,.938,.893]),
'glycolic':([.02564,.05588,.09209,.13644],[.962,.934,.887,.838]),
'pyruvic':([.02267,.04868,.08068,.12020,.16986],[.966,.925,.883,.836,.778]),
'sucrose':(ice['sucrose'][0],[.992,.988,.977,.971,.955,.939,.914,.888]),
'methoxyacetic':([.02185,.04762,.07433,.11760,.16659,.22976],[.969,.958,.939,.912,.880,.807]),
'carbitol':([.01455,.03275,.05434,.08182,.11827],[.997,.982,.975,.933,.904])}
def interp(x,arr):
 return np.interp(x,*arr,left=np.nan,right=np.nan)
wa=[]
for a,c in it.combinations(ice,2):
 for k in range(1,47):
  x=k/200
  T,U=interp(x,ice[a]),interp(x,ice[c])
  g,h=interp(x,bulk[a]),interp(x,bulk[c])
  if not np.isfinite(T+U+g+h):continue
  wa.append((a,c,x,U-T,h-g,np.log(h/g),abs(U-T)>.80000001 and abs(h-g)>.03000001,(U-T)*(h-g)>0))
w=write(wa,'B C x_org delta_Tm_K delta_aw dlnGammaWater resolved same_order','ice_bulk')
for o in [w,w.iloc[np.where((w.x_org*200).round().astype(int)%2==0)[0]]]:
 for y in [o,o[o.resolved]]:
  print('Rows, combinations, concordant, equal pair mean:',len(y),y.groupby(['B','C']).ngroups,y.same_order.sum(),y.groupby(['B','C']).same_order.mean().mean())
print(w[w.resolved].groupby(['B','C']).same_order.agg(['sum','size']))
print(w[(w.B=='sorbitol')&(w.C=='sucrose')&(w.x_org==.07)])

# One result per solute pair for the resolution check
pair=w[w.resolved].groupby(['B','C']).same_order
assert len(w)==308 and w.same_order.sum()==184
assert w.resolved.sum()==115 and w[w.resolved].same_order.sum()==79
assert pair.ngroups==13 and pair.nunique().max()==1 and pair.first().sum()==8
assert len(d)==120 and len(d[['B','C','temp_C']].drop_duplicates())==20
assert d.query("crossing=='bracket' and fusion=='listed'").direction.eq('partial').sum()==9
assert d.query("fusion=='stress'").direction.eq('unresolved').all()
assert d.query("crossing=='linear' and fusion=='listed'").direction.eq('partial').all()
print(d.groupby(['crossing','fusion','direction']).size())

# Only two overlapping solutes also have direct 279.15 K and 289.15 K readings.
a,c='methoxyacetic','carbitol'
for x in [.055]:
 print('x_org',x,'delta melting K',interp(x,ice[c])-interp(x,ice[a]))
 for temp,m,n in [(279.15,[.953,.947,.922,.897],[.943,.935,.916,.900]),(289.15,[.961,.934,.920,.874],[.995,.986,.978,.929]),(298.15,bulk[a][1][:4],bulk[c][1][:4])]:
  print(temp,'delta aw',np.interp(x,bulk[c][0][:4],n)-np.interp(x,bulk[a][0][:4],m))
