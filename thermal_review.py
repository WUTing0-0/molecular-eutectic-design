"""Source-dependence of partial compensation. Run from root after resolution.py.
All terms use K, kJ/mol and J/mol/K. See p321/README.md for material IDs and sources.
No fitting to observed r, and no inferred sign is used to select an input.
"""
from pathlib import Path
from itertools import product
from math import log,exp
from functools import lru_cache
import ast,sys
import pandas as pd
import numpy as np
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
out=Path(__file__).resolve().parent/'p321'
out.mkdir(exist_ok=True)
def read(s):return pd.read_csv(root/s)
R=8.314462618
codes=dict(MGSRCZ='THY',NOOLIS='MEN',CRPUJA='CAM',MWKFXS='DEC',NZNMSO='CCA',ZMBHCY='TOP',GHVNFZ='C10',WWZKQH='C8',LQZZUX='DOD',QWBBPB='XYL')
old={'THY':(324.2,22.01),'MEN':(316.7,12.83),'DEC':(280.1,31.4),'DOD':(297.2,40.2),'CAM':(320.59,3.12),'TOP':(326.4,53.5),'C8':(289.45,21.365),'C10':(304.65,27.89515),'CCA':(301.9,9.2),'XYL':(345.95,20.6555)}
extra={'THY':[(322.8,17.54),(323.5,19.65),(322.7,20.64)],'MEN':[(315.6,13.47),(315.68,12.89),(316.2,11.88),(314.6,13.74)],
'DEC':[(280.,33.67),(280.1,37.66)],'CAM':[(320.6,3.12)],'TOP':[(325.9,58.02),(325.15,39.),(326.15,53.5)],
'C8':[(289.66,21.35),(288.2,19.8),(289.5,21.38),(289.7,21.38)],
'C10':[(304.55,27.798),(304.75,27.5),(304.4,27.99),(303.8,28.3),(304.5,27.82),(300.1,29.217)],
'DOD':[(297.3,40.31),(300.2,40.17)],'CCA':[],'XYL':[(346.,21.024),(345.8,20.29)]}
# Linear heat capacity correlations and alternative near-melting constants.
heat={'THY':[(134.761,-.196),(71.75,0)],'MEN':[(-127.2,.703),(103.8,0),(94.27,0)],'C10':[(65.74,0)],'XYL':[(56.48,0)],'BEN':[(57.86,0)],'SAL':[(37.91,.0636)]}
def b(t,m,h,a=0,k=0):
 return (-1000*h*(1/t-1/m)+a*(m/t-1+log(t/m))+k*(m-t)**2/(2*t))/R
def evaluate(r,l,h,Slo,Shi):
 qlo,qhi=l-Shi,h-Slo
 status='unresolved'
 if not np.isfinite([l,h]).all():status='no_crossing'
 elif Slo*Shi>0 and qlo*qhi>0:
  if Slo*qlo>0:status='reinforced'
  elif l*h<=0:status='opposed_rank_unclear'
  elif l*Slo<0:status='reversed'
  else:status='partial'
 return dict(r=r,r_lo=l,r_hi=h,S_lo=Slo,S_hi=Shi,q_lo=qlo,q_hi=qhi,verdict=status)
def solve(row,params):
 return evaluate(row.r,row.min2,row.max2,min(params[1])-max(params[0]),max(params[1])-min(params[0]))
def props(k,t,vals,cp):
 return [b(t,m,h,a,g) for (m,h),(a,g) in product(vals,cp)]
def box(m,h,u,v):
 return [(m+i*u,h+j*v) for i,j in product([-1,1],repeat=2)]
def cap(k):return [(0,0)]+heat.get(k,[])
@lru_cache(None)
def ranges(k,t,mode):
 vals=[old[k]]+extra[k]
 cp=cap(k)
 if mode=='wide_union':
  # Includes the original rectangular stress over Tm,H and the original heat capacity allowance.
  m,h=old[k]
  vals+=box(m,h,2,h*.1)
  cp+=[(-50,0),(50,0)]
 if mode=='source_stress':
  vals=[x for m,h in vals for x in box(m,h,2,h*.1)]
  cp=[(a+i,g) for a,g in cp for i in (-50,50)]
 if mode=='alternative_form':
  vals=[(310.,11.4),(308.7,6.7),(304.3,7.3)] if k=='MEN' else vals
  if k=='MEN':cp=[(0,0)]
 return props(k,t,vals,cp),min(i[0] for i in vals)
d=read('p315/representatives.csv')
sel=read('Fig4C.csv').query('partial')
def code(i):return codes.get(i[:6],'-')
eligible=d[d.B.str[:6].isin(codes)&d.C.str[:6].isin(codes)]
assert set(sel.id)<=set(eligible.id)
rows=[]
for x in eligible.itertuples():
 B,C=code(x.B),code(x.C)
 t=x.temp+273.15
 assert abs(x.S-(b(t,*old[C])-b(t,*old[B])))<1e-8
 for mode in ('listed','wide_union','source_stress','alternative_form'):
  if mode=='alternative_form' and 'MEN' not in (B,C):continue
  vs=[ranges(k,t,mode) for k in (B,C)]
  item=solve(x,[z[0] for z in vs])
  if mode in ('wide_union','source_stress'):
   item=evaluate(x.r,x.min2,x.max2,min(item['S_lo'],x.Smin-x.cp),max(item['S_hi'],x.Smax+x.cp))
  minm=min(z[1] for z in vs)
  if code(x.fixed)!='-':minm=min(minm,ranges(code(x.fixed),t,mode)[1])
  if minm<=t+1:item['verdict']='outside'
  rows.append(dict(id=x.id,subset=x.id in set(sel.id),A=code(x.fixed),B=B,C=C,temp_C=x.temp,scenario=mode,**item))
z=pd.DataFrame(rows)
print('covered subset of 78',len(eligible))
print(pd.crosstab(z.scenario,z.verdict))
print(z[z.subset].pivot(index='id',columns='scenario',values='verdict'))
x=d[d.id==4342].iloc[0]
p=[]
for name,yy,mm in [('same_paper',box(322.8,17.54,.4,.43),box(316.7,12.83,.4,.36)),('alpha_transfer',box(322.8,17.54,.4,.43),box(315.60,13.47,.02,.06))]:
 for group,cs in [('zero',[[(0,0)]]*2),('linear',[[heat[k][0]] for k in ('THY','MEN')]),('both_nonzero',[heat[k] for k in ('THY','MEN')]),('heat_union',[cap(k) for k in ('THY','MEN')]),('extended',[[(-50,0),(50,0)]+cap(k) for k in ('THY','MEN')])]:
  res=solve(x,[props(k,272.15,y,c) for k,y,c in zip(('THY','MEN'),[yy,mm],cs)])
  p.append(dict(id=4342,reference=name,cp_model=group,**res))
print(pd.DataFrame(p)[['reference','cp_model','S_lo','S_hi','q_hi','verdict']].round(5))
for y,h in [(322.8,17.54),(324.2,22.01)]:
 for k in [0,1]:
  S=b(272.15,316.7,12.83,*cap('MEN')[k])-b(272.15,y,h,*cap('THY')[k])
  print('THY',h,'linear Cp?',k,'S',S,'exp(S)',exp(S))
# Acid control: all original paired references, and a separate paired calorimetry route.
a=read('p319/acid_branch.csv')
f=next(ast.literal_eval(n.value) for n in ast.parse((root/'independent_checks.py').read_text('utf8')).body if isinstance(n,ast.Assign) and getattr(n.targets[0],'id',None)=='fus')
f['SAL']+=[(431.35,27.09)]
f['BEN']+=[(395.522,18.)]
g={'BEN':box(395.522,18.,.10,.10),'SAL':box(431.35,27.09,1.1,.68),'CIN':f['CIN']}
acid=[]
for y in a.query('fusion=="stress"').itertuples():
 t=y.temp_C+273.15
 for s in ('listed_cp','paired_calorimetry','paired_residual','paired_wide_CIN','all_SAL','paired_all_fusion','all_sources_stress'):
  phases=[];low=[]
  for k in [y.B,y.C]:
   vals=f[k] if s in ('listed_cp','all_sources_stress') else g[k]
   if s in ('all_SAL','paired_all_fusion') and k=='SAL':vals=f[k]+g[k]
   if s=='paired_all_fusion' and k=='BEN':vals=f[k]+g[k]
   cp=heat.get(k,[(0,0)])
   if s in ('listed_cp','all_sources_stress'):cp=cap(k)
   pad=50 if k=='CIN' or s in ('paired_residual','all_sources_stress') else 0
   if k=='CIN' and s=='paired_wide_CIN':pad=100
   if s=='all_sources_stress':vals=[v for m,h in vals for v in box(m,h,2,h*.1)]
   low.extend(m for m,h in vals)
   phases.append(props(k,t,vals,[(a0+j,k0) for a0,k0 in cp for j in [-pad,pad]]))
  l,u=min(phases[1])-max(phases[0]),max(phases[1])-min(phases[0])
  ok=t+1<min(low)
  acid.append(dict(B=y.B,C=y.C,temp_C=y.temp_C,scenario=s,valid=ok,common11=t+1<min(m for k in (y.B,y.C) for m,h in f[k])-2,r_lo=y.rmin,r_hi=y.rmax,S_lo=l,S_hi=u,q_lo=y.rmin-u,q_hi=y.rmax-l,partial=evaluate(0,y.rmin,y.rmax,l,u)['verdict']=='partial'))
ac=pd.DataFrame(acid)
for name,v in ac.groupby('scenario'):
 print(name,'grid,eligible,common',[(int(u.partial.sum()),len(u)) for u in [v,v[v.valid],v[v.common11]]],v[v.valid&v.partial].groupby(['B','C']).temp_C.apply(list).to_dict())
# Recheck all matched temperatures on the same diagrams, holding the selection of the nine fixed.
assert (ac[ac.common11 & ac.scenario.eq('paired_calorimetry') & ac.partial].B=='SAL').all()
assert (ac[ac.common11 & ac.scenario.eq('paired_calorimetry') & ac.partial].C=='CIN').all()
assert len(ac[ac.common11 & ac.scenario.eq('paired_calorimetry') & ac.partial])==5
# Combined bounds can only reduce the count of resolved cases.
for mode,n in [('listed',9),('wide_union',7),('source_stress',5)]:
 assert len(z[z.subset & z.scenario.eq(mode) & z.verdict.eq('partial')])==n
assert len(ac)==140 and len(z[z.scenario=='listed'])==30
assert z[z.subset & z.scenario.eq('source_stress') & z.verdict.eq('outside')].id.tolist()==[3589]
for mode,N,P,M in [('paired_calorimetry',19,8,5),('all_SAL',19,3,0),('paired_residual',19,8,5),('paired_wide_CIN',19,8,5),('paired_all_fusion',17,2,0),('listed_cp',17,2,0),('all_sources_stress',11,0,0)]:
 rows=ac[ac.scenario==mode]
 assert rows.valid.sum()==N and rows[rows.valid].partial.sum()==P and rows[rows.common11].partial.sum()==M
 assert rows.common11.sum()==11 and rows[rows.common11].valid.all()
assert np.isclose(b(300,310,1,0,1)-b(300,310,1),100/(2*300*R))
for tab,name in [(z,'branches'),(pd.DataFrame(p),'decanol'),(ac,'acids')]:
 tab.to_csv(out/(name+'.csv'),index=False,lineterminator='\n',float_format='%.12g')
