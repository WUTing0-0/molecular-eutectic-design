"""Matched-study and boundary checks. Run after followup.py. No imputing missing branches."""
from pathlib import Path
import pandas as pd, numpy as np,sys,math,itertools as it
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
out=Path(__file__).resolve().parent
def save(df,path):df.to_csv(out/(path+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
def read(s):return pd.read_csv(root/s)
eps=1e-9
def sign(l,h):return np.where(l>eps,1,np.where(h< -eps,-1,0))
def partial(l,h,L,H):return ((l>eps)&(L>h+eps))|((h< -eps)&(H<l-eps))
def same(x,y):assert np.allclose(x,y,rtol=0,atol=1e-8,equal_nan=True)
def mid(a,key):
 z=a.sort_values([key,'temp']).copy()
 g=z.groupby(key)
 return z[g.cumcount()==((g.temp.transform('size')-1)//2)].copy()
def strict(z):return ~z.filled&~z.doi.isin(['10.1016/j.molliq.2022.120582','10.1021/je060146z'])
a=read('p314/contrasts.csv').query("panel=='B'").merge(read('p315/brackets.csv'),on=['id','temp'],validate='1:1')
a=a.merge(pd.read_csv(out/'fixed_inputs.csv'),on=['id','temp'],validate='1:1')
assert len(a)==631 and a.id.nunique()==78
same(a.logA_nom,a.logA)
assert ((a.logA_L0<=a.logA+eps)&(a.logA_H0>=a.logA-eps)).all()
a['common_ok']=a.min2.notna()
assert a[a.common_ok].logA_L.notna().all()
a['fixed_direction']=sign(a.logA_L,a.logA_H)
a['nominal_partial']=partial(a.r,a.r,a.S,a.S)
a['bracket_only']=partial(a.min2,a.max2,a.S,a.S)
a['common_partial']=partial(a.min2,a.max2,a.Smin-a.cp,a.Smax+a.cp)
rep=read('p315/representatives.csv')
r=mid(a,'id').merge(rep[['id','temp','strict','same']],on=['id','temp'],validate='1:1')
assert len(r)==78 and r.common_partial.sum()==9
for x in (r,r[r.same],r[r.strict]):
 print('both arms',len(x),'in bounds',x.common_ok.sum(),'fixed resolved',sum(x.common_ok&(x.fixed_direction!=0)))
s=pd.read_csv(out/'single_inputs.csv')
k=['doi','fixed','B','C']
s=s.merge(rep.query('same')[['doi1','fixed','B','C','id']].rename(columns={'doi1':'doi'}),how='left',on=k,validate='m:1')
s['strict']=strict(s)
s['additional']=s.id.isna()
s['qualified']=s.min2.notna()
s['partial']=partial(s.min2,s.max2,s.Smin-s.cp,s.Smax+s.cp)
s['r_sign']=sign(s.min2,s.max2)
s['S_sign']=sign(s.Smin-s.cp,s.Smax+s.cp)
m=a[a.doi1==a.doi2].merge(s[s.id.notna()],on=['id','temp'],suffixes=('_b','_s'),validate='1:1')
assert len(m)==sum(a.doi1==a.doi2)
for field in ['r','S','Smin','Smax','cp','min1','max1','min2','max2','rmin','rmax']:
 z=m[m.common_ok] if field in ('min2','max2','rmin','rmax','Smin','Smax') else m
 same(z[field+'_b'],z[field+'_s'])
print('matched',len(m))
for add,z in s.groupby('additional'):
 print('one side added',add,len(z),z.key.nunique(),z[z.qualified].key.nunique(),z.qualified.sum(),z[z.partial].key.nunique(),z.partial.sum(),sum(z.r_sign!=0))
assert (len(s),s.key.nunique(),s.qualified.sum(),s[s.qualified].key.nunique())==(369,39,255,24)
assert set(s[s.partial].id)=={4342} and sum(s.partial)==5
sm=s.groupby(['key','doi','fixed','B','C','additional','strict'],as_index=False).agg(id=('id','first'),low=('temp','min'),high=('temp','max'),T_count=('temp','size'),bounded=('qualified','sum'),rank=('r_sign',lambda x:sum(x!=0)),partial=('partial','sum'))
save(sm,'single_summary')
u=pd.read_csv(out/'added_calorimetry.csv').query("additional_input=='central'").rename(columns={'temp_C':'temp'})
v=a.merge(u,on=['id','temp'],validate='1:1').merge(r[['id','strict','same']],on='id',validate='m:1')
v['eligible']=~v.updated.isin(['no_bracket','melt_cutoff'])
v['thermal_only']=partial(v.r,v.r,v.S_lower,v.S_upper)
v['extended']=partial(v.min2,v.max2,v.S_lower,v.S_upper)
v['rank']=sign(v.min2,v.max2)
v['solid_sign']=sign(v.S_lower,v.S_upper)
v['liquid_sign']=sign(v.q_lower,v.q_upper)
assert (v[v.eligible].extended==v[v.eligible].updated.eq('partial')).all()
keys='id temp middle strict same eligible r min2 max2 S S_lower S_upper q_lower q_upper rank solid_sign liquid_sign nominal_partial bracket_only thermal_only common_partial extended logA logA_L logA_H fixed_direction'.split()
save(v[keys].sort_values(['id','temp']),'axis_breakdown')
j=v[v.strict&v.eligible];assert j.middle.sum()==7 and len(j)==57
for z in [j[j.middle],j]:
 print('strict',len(z),z[keys[17:22]].sum().values,[(z[k]!=0).sum() for k in keys[14:17]])
 print('q sign nominal r',sum(sign(z.r-z.S_upper,z.r-z.S_lower)!=0))
print(j[j.middle][['id']+keys[14:22]].to_string(index=False))
# A separate source for the C10 to C12 contrast. Use only data where both reported blocks cover the temperature.
o=pd.read_csv(out/'acid_inputs.csv')
assert (o.B_n.eq(10)&o.C_n.eq(12)&o.blockC.eq(1)).all()
g=a[a.id==4775].copy()
assert g.B.str.startswith('GHVNFZ').all() and g.C.str.startswith('POULHZ').all() and g.fixed.str.startswith('NOOLIS').all()
d=o[o.arm=='acid'].merge(g,on='temp',validate='m:1')
w=o[o.arm=='fixed'].merge(d,on=['blockB','temp'],suffixes=('_A',''),validate='1:1')
w=w[w.groupby('temp').blockB.transform('nunique')==2]
assert set(w.temp)==set(range(25,30))
assert w[w.lo_A.notna()&w.lo.notna()&w.common_ok].temp.unique().tolist()==[26,27,28]
assert (w.logA>0).all() and (w.log_ratio_A<0).all()
assert not sign(w.lo_A,w.hi_A).any() and not sign(w.logA_L,w.logA_H).any()
assert ((w[w.temp<=28].hi<0)&(w[w.temp<=28].max2<0)).all()
print('independent brackets at both ends',w[w.lo_A.notna()&w.lo.notna()&w.common_ok].temp.unique())
print(w[['temp','blockB','r','log_ratio','logA','log_ratio_A']].round(4).to_string(index=False))
def b(t,m,h,cp=0):return (1000*h*(1/m-1/t)+cp*((m-t)/t-math.log(m/t)))/8.314462618
# Paired T and H. Separate NIST entry for Moreno kept only to check a discrepancy from Table 4.
refs={'Alhadid_Table1':(303.9,28.39,316.6,35.81),'Schaake_NIST':(304.55,27.798,316.98,36.295),'Moreno_Table4':(303.8,28.3,316.2,36.1),'Moreno_NIST_check':(303.8,28.3,316.6,36.1)}
res=[]
for z in w.itertuples():
 for label,(m,h,k,y) in refs.items():
  K=z.temp+273.15
  S=b(K,k,y)-b(K,m,h)
  for study,r0,l,h0 in [('Alhadid_'+str(z.blockB),z.log_ratio,z.lo,z.hi),('Martins',z.r,z.min2,z.max2)]:
   if study=='Martins' and z.blockB==2:continue
   row=(z.temp,study,label,r0,l,h0,math.exp(r0),S,r0-S,l-S,h0-S)
   if label=='Moreno_Table4':
    V=[]
    for c in (0,50):
     vals=[b(K,k+i*.4,y+j*.8,s*c)-b(K,m+u*.6,h+v*.7,t*c)for i,j,s,u,v,t in it.product([-1,1],repeat=6)]
     V.extend([min(vals),max(vals),r0-max(vals),r0-min(vals)])
   else:V=[np.nan]*8
   res.append((*row,*V))
f=pd.DataFrame(res,columns='temp report solid r lo hi ratio S q qlo qhi Smin Smax qmin qmax Smin_Cp Smax_Cp qmin_Cp qmax_Cp'.split())
save(f,'paired_acids')
t=f[(f.temp==25)&(f.solid!='Moreno_NIST_check')]
print(t[['report','solid','ratio','S','q','qlo','qhi','qmin','qmax']].round(5).to_string(index=False))
assert len(t)==9 and (t.q>0).all() and (t.qlo<0).all() and (t.qhi>0).all()
assert (t.hi<0).all()
print('discrepancy',f.query("temp==25 and report=='Martins'").S.values)
assert list(j[j.middle][keys[17:22]].sum())==[5,2,0,1,0] and list(j[keys[17:22]].sum())==[39,15,4,4,0]
assert [int((j[j.middle][k]!=0).sum()) for k in ('rank','solid_sign','liquid_sign')]==[5,6,0]
assert r.same.sum()==25 and sum(r.common_ok&r.same)==21 and not r[r.common_ok&r.same].fixed_direction.any()
assert sm[sm.additional].shape[0]==14 and sum(sm.additional&(sm.bounded>0))==3
assert sum(sm.additional*sm.partial)==0 and len(w)==10
picked=j[j.liquid_sign!=0]
assert set(picked.id)=={5980} and list(sorted(picked.temp))==[23,24] and (picked['rank']==0).all()
assert (picked.solid_sign*picked.liquid_sign==-1).all()
st=pd.read_csv(out/'added_calorimetry.csv').query("additional_input=='stress' and id==5980 and temp_C in [23,24]")
assert dict(zip(st.temp_C,st.updated))=={23:'uncertain',24:'melt_cutoff'}
print('cross-checks completed')
