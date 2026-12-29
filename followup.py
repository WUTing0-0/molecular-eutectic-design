"""P323 follow-up to v1.14.0. Run python followup.py [extracted root].
Reads the derived tables and parameter literals only. No refitting or new observations.
See p321/README.md, p319/README.md and FOLLOWUP.md for provenance and limits.
"""
import ast,math,itertools as it,sys
from pathlib import Path
import pandas as pd
import numpy as np
out=Path(__file__).resolve().parent
root=Path(sys.argv[1]) if len(sys.argv)>1 else out
def read(s):return pd.read_csv(root/s)
def save(d,n):
 d.to_csv(out/(n+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
def literal(name,k):
 return next(ast.literal_eval(a.value) for a in ast.parse((root/name).read_text('utf8')).body if isinstance(a,ast.Assign) and isinstance(a.targets[0],ast.Name) and a.targets[0].id==k)
old,extra,heat=[literal('thermal_review.py',s) for s in ['old','extra','heat']]
fus=literal('independent_checks.py','fus')
R=8.314462618
def b(t,m,h,a=0,g=0):
 return (1000*h*(1/m-1/t)+a*((m-t)/t-math.log(m/t))+g*(m-t)**2/(2*t))/R
def box(m,h,u,v):
 return [(m+x,h+y)for x,y in it.product([-u,u],[-v,v])]
def classify(rl,ru,sl,su):
 if not np.isfinite([rl,ru]).all():return 'no_bracket'
 assert sl<=su and rl<=ru
 def sign(l,u):return 1 if l>1.e-9 else -1 if u< -1.e-9 else 0
 a,c,d=sign(sl,su),sign(rl,ru),sign(rl-su,ru-sl)
 if not a or not d:return 'uncertain'
 if a==d:return 'reinforced'
 if not c:return 'opposed_no_rank'
 return 'partial' if a==c else 'reversal'
def par(k,t,mode):
 f=[old[k]]+extra[k]
 H=[(0,0)]+heat.get(k,[])
 if mode=='wide_union':
  m,h=old[k]
  f+=box(m,h,2,h*.1)
  H+=[(-50,0),(50,0)]
 if mode=='source_stress':
  f=[p for m,h in f for p in box(m,h,2,h*.1)]
  H=[(a+j,g) for a,g in H for j in [-50,50]]
 q=[b(t,m,h,a,g) for (m,h),(a,g) in it.product(f,H)]
 return min(q),max(q),min(m for m,h in f)
archive=read('p321/branches.csv')
meta=archive.query("scenario=='wide_union'")[['id','A','B','C','temp_C','subset']].rename(columns={'temp_C':'middle'})
meta=meta.merge(read('p315/representatives.csv')[['id','strict']],on='id',validate='1:1')
a=read('p314/contrasts.csv').query("panel=='B'").merge(read('p315/brackets.csv'),on=['id','temp'],validate='1:1')
assert len(a)==631 and a.id.nunique()==78
a=a.drop(columns=['B','C']).merge(meta,on='id',validate='m:1')
assert len(a)==242 and a.id.nunique()==30
assert a.groupby('id').temp.apply(lambda x:sorted(x)[(len(x)-1)//2]).to_dict()==dict(zip(meta.id,meta.middle))
res=[]
for r in a.itertuples():
 t=r.temp+273.15
 assert abs(r.S-(b(t,*old[r.C])-b(t,*old[r.B])))<1e-8
 for mode in ('common','wide_union','source_stress'):
  lo,hi=r.Smin-r.cp,r.Smax+r.cp
  code=classify(r.min2,r.max2,lo,hi)
  if mode!='common' and code!='no_bracket':
   c,d=par(r.B,t,mode),par(r.C,t,mode)
   lo,hi=min(lo,d[0]-c[1]),max(hi,d[1]-c[0])
   lower=min(c[2],d[2],par(r.A,t,mode)[2] if r.A in old else math.inf)
   code=classify(r.min2,r.max2,lo,hi) if t+1<lower else 'melt_cutoff'
  res.append(dict(id=r.id,A=r.A,B=r.B,C=r.C,doi1=r.doi1,doi2=r.doi2,source_strict=r.strict,filled=r.filled,temp_C=r.temp,middle=r.middle==r.temp,original_nine=r.subset,TOPO='TOP' in (r.A,r.B,r.C),scenario=mode,r_lower=r.min2,r_upper=r.max2,S_lower=lo,S_upper=hi,q_lower=r.min2-hi,q_upper=r.max2-lo,verdict=code))
w=pd.DataFrame(res)
w['partial']=w.verdict.eq('partial')
w['eligible']=~w.verdict.isin(['no_bracket','melt_cutoff'])
pivot=w.pivot(index=['id','temp_C'],columns='scenario',values='partial')
assert (pivot.source_stress<=pivot.wide_union).all() and (pivot.wide_union<=pivot.common).all()
m=w[w.middle]
chk=m.merge(archive,on=['id','scenario'],validate='1:1')
assert len(chk)==60 and chk.partial.equals(chk.verdict_y=='partial')
for x in ['S_lower','S_upper']:
 sub=chk[chk.eligible]
 assert np.allclose(sub[x],sub['S_lo' if x=='S_lower' else 'S_hi'],atol=1e-8)
save(w,'all_temperatures')
u=w.groupby(['scenario','id','A','B','C','doi1','doi2','source_strict','filled','original_nine','TOPO'],as_index=False).agg(n=('eligible','size'),eligible=('eligible','sum'),partial=('partial','sum'))
u=u.merge(m[['id','scenario','verdict']].rename(columns={'verdict':'middle_result'}),on=['scenario','id'],validate='1:1')
save(u,'by_comparison')
for mode,g in u.groupby('scenario'):
 v=g[g.middle_result=='partial']
 print(mode,'grid/eligible/partial, IDs eligible/any/2+/mid, mid remains all covered',g.n.sum(),g.eligible.sum(),g.partial.sum(),(g.eligible>0).sum(),(g.partial>0).sum(),(g.partial>=2).sum(),len(v),(v.partial==v.eligible).sum())
 print(g[g.partial>0][['id','eligible','partial','source_strict','filled','middle_result']].to_string(index=False))
rows=[]
for mode,d in u.groupby('scenario'):
 for name,z in [('all',d),('strict',d[d.source_strict]),('no_TOPO',d[~d.TOPO]),('no_fill',d[~d.filled]),('no_both',d[~d.TOPO & ~d.filled]),('no_both_no_flagged_sources',d[(~d.TOPO)&(~d.filled)&(~d.doi1.isin(['10.1016/j.molliq.2022.120582','10.1021/je060146z']))&(~d.doi2.isin(['10.1016/j.molliq.2022.120582','10.1021/je060146z']))])]+[('omit_'+s,d[(d.doi1!=s)&(d.doi2!=s)]) for s in sorted(set(d.doi1)|set(d.doi2))]+[('remove_material_'+k,d[~d[['A','B','C']].eq(k).any(axis=1)])for k in sorted(old)]:
  rows.append((mode,name,len(z),sum(~z.middle_result.isin(['no_bracket','melt_cutoff'])),sum(z.middle_result=='partial'),sum(z.eligible>0),sum(z.partial>0),sum(z.partial>=2)))
q=pd.DataFrame(rows,columns='mode selection n mid_eligible mid_partial any_eligible any_partial two_or_more'.split())
save(q,'dependence')
print(q.query("mode=='wide_union'").iloc[:6].to_string(index=False))
# Lovastatin controls. Acid substitution at the same temperatures. NIST SRD 69 and
# Nordstrom & Rasmuson (10.1021/je060134d), Svard et al. (10.1021/acs.cgd.9b01253) Table 1.
# Source attribution follows the NIST fusion table (CAS 69-72-7).
sources=['Rabinovich 1986','Good 2009','Pena 2009','Pinto 2005','Domalski compilation 1996']
raw=list(zip(sources,fus['SAL']))
G=box(431.35,27.09,1.10,.68)
H=box(431.35,27.09,.35,.17)
alternatives={label:[p] for label,p in raw}
alternatives['Nordstrom central']=[(431.35,27.09)]
alternatives['Table 1 ref104']=H
alternatives['ThermoML ref103']=G
alternatives['All']=[p for label,p in raw]+[(431.35,27.09)]+G
for p in dict.fromkeys(fus['SAL']):
 alternatives['omit_'+str(p[1])]=[v for v in alternatives['All'] if v!=p]
base=read('p321/acids.csv')
f=base.query("scenario=='paired_calorimetry' and common11")
assert len(f)==11
others=read('p319/acid_branch.csv')
rcheck=[]
for x in f.itertuples():
 t=x.temp_C+273.15
 for label,s in alternatives.items():
  def phase(k):
   if k=='CIN':return [b(t,m,h,c) for m,h in fus[k] for c in [-50,50]]
   return [b(t,m,h,*heat[k][0]) for m,h in (s if k=='SAL' else box(395.522,18,.10,.1))]
  L=phase(x.B);U=phase(x.C)
  sl,su=min(U)-max(L),max(U)-min(L)
  if label in ('All','ThermoML ref103'):
   check=base[(base.temp_C==x.temp_C)&(base.B==x.B)&(base.C==x.C)&(base.scenario==('all_SAL' if label=='All' else 'paired_calorimetry'))].iloc[0]
   assert abs(sl-check.S_lo)+abs(su-check.S_hi)<1e-8
  for method in ('bracket','linear','intercept'):
   e=others[(others.B==x.B)&(others.C==x.C)&(others.temp_C==x.temp_C)&(others.crossing==method)&(others.fusion=='listed')].iloc[0]
   if method=='bracket':assert np.allclose([e.rmin,e.rmax],[x.r_lo,x.r_hi])
   v=classify(e.rmin,e.rmax,sl,su)
   rcheck.append([label,x.B,x.C,x.temp_C,method,e.rmin,e.rmax,sl,su,e.rmin-su,e.rmax-sl,v])
z=pd.DataFrame(rcheck,columns='source B C temp_C extraction r_lo r_hi S_lo S_hi q_lo q_hi verdict'.split())
save(z,'salicylic_reference')
z['n']=z.verdict=='partial'
print(z.groupby(['source','extraction']).n.sum().unstack())
# Limiting salicylic acid enthalpy H* for S_lower > r_upper at fixed salicylic Tm.
# The equality is diagnostic only. No parameter is estimated from observations.
bounds=[]
for x in f.query("B=='SAL' and C=='CIN'").itertuples():
 t=x.temp_C+273.15
 c=min(b(t,m,h,cp) for m,h in fus['CIN'] for cp in [-50,50])
 assert x.r_lo>0
 for m in sorted(set([m for m,h in alternatives['All']])):
  heat_only=b(t,m,0,*heat['SAL'][0])
  threshold=(x.r_hi-c+heat_only)*R/(1000*(1/t-1/m))
  assert abs(c-b(t,m,threshold,*heat['SAL'][0])-x.r_hi)<1e-10
  bounds.append([x.temp_C,m,x.r_hi,threshold])
tt=pd.DataFrame(bounds,columns='temp_C Tm_K r_hi threshold_kJ_mol'.split())
save(tt,'threshold')
print(tt[tt.Tm_K==431.35].round(4).to_string(index=False))

# Compare the extraction method and temperature offsets without changing thermal inputs.
# Both grid and intercept perturbations are diagnostics on the same published curves.
# See NOTICE.md for Araya-Sibaja et al. (2019), 10.3390/pharmaceutics11030112, CC BY 4.0.
knots=literal('independent_checks.py','acids')
def limit(k,t,style,err):
 y=knots[k]
 x=np.arange(len(y))*.1
 if style.endswith('intercept'):
  x[-1]=dict(BEN=.19,SAL=.40,CIN=.14)[k]
 assert y[-1]<=t-err<=t+err<=y[0]
 if style.startswith('linear'):
  return [1-np.interp(u,y[::-1],x[::-1]) for u in [t-err,t+err]]
 j=[i for i in range(len(y)-1)if y[i]+err>=t and y[i+1]-err<=t]
 if style.startswith('strict'):
  # Under strict monotonicity a displaced point at the exact target pins the crossing there.
  return [1-x[next(i for i,v in enumerate(y) if v+err<=t)],1-x[max(i for i,v in enumerate(y) if v-err>=t)]]
 return [1-x[max(j)+1],1-x[min(j)]]
rows=[]
for x in base[base.scenario.isin(['paired_calorimetry','all_SAL','all_sources_stress'])&base.common11].itertuples():
 for err,style,anchor in it.product([0,1],['linear','bracket','strict'],['plotted','intercept']):
  u=limit(x.B,x.temp_C,style+anchor,err)
  v=limit(x.C,x.temp_C,style+anchor,err)
  l,h=math.log(v[0]/u[1]),math.log(v[1]/u[0])
  if style=='bracket' and err==1 and anchor=='plotted':assert abs(l-x.r_lo)+abs(h-x.r_hi)<1e-8
  if style=='linear' and err==0:
   t=others.query("fusion=='listed' and temp_C==@x.temp_C and B==@x.B and C==@x.C")
   q=t[t.crossing==('linear' if anchor=='plotted' else 'intercept')].iloc[0]
   assert abs(l-q.rmin)+abs(h-q.rmax)<1e-8
  rows.append([x.scenario,x.B,x.C,x.temp_C,err,style,anchor,*u,*v,l,h,x.S_lo,x.S_hi,l-x.S_hi,h-x.S_lo,classify(l,h,x.S_lo,x.S_hi)])
e=pd.DataFrame(rows,columns='scenario B C temp_C offset_K shape anchor xB_lo xB_hi xC_lo xC_hi r_lo r_hi S_lo S_hi q_lo q_hi verdict'.split())
save(e,'reading_method')
e['p']=e.verdict=='partial'
print(e.groupby(['shape','anchor','offset_K','scenario']).p.sum().unstack().to_string())
print(e.query("temp_C in [123,124] and scenario=='paired_calorimetry' and offset_K==1 and shape=='bracket'").to_string(index=False))


# Table 2, Alhadid et al. Molecules 2020, 25, 1077 (10.3390/molecules25051077).
# Pure materials measured in triplicate. The reported standard deviations describe
# repeatability in that work and are not uncertainties for samples in other studies.
ref16={'MEN':(314.6,13.74,.1,.5),'C8':(288.,21.43,.7,.3),
       'CCA':(299.4,10.69,1.1,.2),'C10':(303.9,28.39,.1,.7)}
# Run three independent additions to the archived ranges, one at a time.
new=[]
import copy
backup=copy.deepcopy(extra)
for add in ('central','one_sd','stress'):
 extra=copy.deepcopy(backup)
 for k,(m,h,u1,u2) in ref16.items():
  extra[k]+=box(m,h,u1,u2) if add=='one_sd' else [(m,h)]
 mode='source_stress' if add=='stress' else 'wide_union'
 for r in w[w.scenario==mode].itertuples():
  t=r.temp_C+273.15
  lo,hi=r.S_lower,r.S_upper
  label=r.verdict
  if r.eligible:
   c,d=par(r.B,t,mode),par(r.C,t,mode)
   lo,hi=min(lo,d[0]-c[1]),max(hi,d[1]-c[0])
   lower=min(c[2],d[2],par(r.A,t,mode)[2] if r.A in old else math.inf)
   label=classify(r.r_lower,r.r_upper,lo,hi) if t+1<lower else 'melt_cutoff'
  new.append([r.id,r.temp_C,r.middle,add,r.verdict,label,lo,hi,r.r_lower-hi,r.r_upper-lo])
extra=backup
s=pd.DataFrame(new,columns='id temp_C middle additional_input prior updated S_lower S_upper q_lower q_upper'.split())
save(s,'added_calorimetry')
print('Changes from Table 2 of reference 16')
print(s[s.prior!=s.updated].groupby(['additional_input','id','prior','updated']).size())
print(s.query("id==4343 and middle").round(5).to_string(index=False))
print(s[s.middle].groupby(['additional_input','updated']).size())
print('strict touch rule')
print(e.query("temp_C==124 and scenario=='paired_calorimetry' and anchor=='plotted' and offset_K==1").to_string(index=False))


# Test the reported checks against their respective observations and denominators.
for i in ('central','one_sd','stress'):
 h=s[s.additional_input==i]
 assert (len(h),h.id.nunique())==(242,30)
 assert (~h.updated.isin(['no_bracket','melt_cutoff'])).sum()==(144 if i=='stress' else 163)
 assert (h.updated=='partial').sum()==(36 if i=='stress' else 48)
 assert (h.middle & (h.updated=='partial')).sum()==(4 if i=='stress' else 7)
 if i!='stress':assert h.prior.equals(h.updated)
 assert not ((h.prior!='partial')&(h.updated=='partial')).any()
v=w.query("scenario=='wide_union' and eligible")
assert (v.source_strict.sum(),v[v.source_strict].id.nunique())==(57,7)
assert not v[v.source_strict].partial.any() and (v.partial&v.TOPO).sum()==37
assert (v[v.partial].doi1!=v[v.partial].doi2).all()
assert v[v.partial].id.nunique()==10
allmain=v[v.middle & v.partial]
assert len(allmain)==7 and allmain.TOPO.sum()==4
assert (v.groupby('id').partial.sum()>=2).sum()==7
adjacent=v.groupby('id')[['partial','temp_C']].apply(lambda x: np.any(np.diff(sorted(x[x.partial].temp_C))==1))
assert adjacent.sum()==6
print('at least two adjacent temperatures',adjacent[adjacent].index.tolist())
for scenario,ns in [('paired_calorimetry',[11,6,5]),('all_SAL',[11,0,0]),('all_sources_stress',[0,0,0])]:
 for a0 in ['plotted','intercept']:
  g=e[(e.scenario==scenario)&(e.offset_K==1)&(e.anchor==a0)]
  assert g.groupby('shape').p.sum().loc[['linear','strict','bracket']].tolist()==ns
  assert (g.groupby('shape').size()==11).all()
t2=tt[tt.Tm_K==431.35]
assert np.isclose(t2.loc[t2.temp_C==123,'threshold_kJ_mol'].item(),24.4727,atol=.0001)
assert np.isclose(t2.loc[t2.temp_C==124,'threshold_kJ_mol'].item(),28.8332,atol=.0001)
extra=copy.deepcopy(backup)
for k,(m,h,um,uh) in ref16.items():extra[k]+=[(m,h)]
for r in w[w.middle&w.original_nine&(w.scenario=='common')].itertuples():
 t=r.temp_C+273.15
 c,d=par(r.B,t,'listed'),par(r.C,t,'listed')
 assert t+1<min(c[2],d[2],par(r.A,t,'listed')[2])
 assert classify(r.r_lower,r.r_upper,d[0]-c[1],d[1]-c[0])=='partial'
print('P323 regression checks passed')

