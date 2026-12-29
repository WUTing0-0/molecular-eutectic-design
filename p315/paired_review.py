"""Run python p315/paired_review.py from the repository root. Requires numpy and pandas."""
from pathlib import Path
import sys,numpy as np,pandas as pd
here=Path(__file__).resolve().parent
root=Path(sys.argv[1]) if len(sys.argv)>1 else here.parent
x=pd.read_csv(root/'p314/contrasts.csv')
b=x[x.panel=='B'].merge(pd.read_csv(here/'brackets.csv'),on=['id','temp'],validate='1:1')
assert len(b)==631
def med(a):
 v=a.sort_values(['id','temp']).copy()
 g=v.groupby('id')
 return v[g.cumcount()==((g.temp.transform('size')-1)//2)].copy()
def test(a,lo,hi,lower,upper):
 return ((lower>0)|(upper<0))&((hi<lower)|(lo>upper))
b["same"]=b.doi1.eq(b.doi2)
b["linear"]=test(b,b.rmin,b.rmax,b.Smin,b.Smax)
b["local"]=test(b,b.min1,b.max1,b.S,b.S)
b["bounded"]=test(b,b.min2,b.max2,b.Smin,b.Smax)
b["heat"]=test(b,b.rmin,b.rmax,b.Smin-b.cp,b.Smax+b.cp)
b["both"]=test(b,b.min2,b.max2,b.Smin-b.cp,b.Smax+b.cp)
assert (b[['S','q']].abs()>1e-9).all().all()
b['opposed']=b.S*b.q<0
assert (b.min1<=b.r+1e-9).all() and (b.max1>=b.r-1e-9).all()
assert b.min2.isna().equals(b.rmin.isna())
assert (b.dropna().min2<=b.dropna().rmin+1e-9).all() and (b.dropna().max2>=b.dropna().rmax-1e-9).all()
assert not (b.bounded&~b.linear).any()
b['strict']=b.same&~b.filled&~b.doi1.isin(['10.1016/j.molliq.2022.120582','10.1021/je060146z'])
z=med(b)
assert len(z)==78 and z.linear.sum()==21 and z.bounded.sum()<=21
print('Unique retained molecules, distinct B/C, sources, source curves',z.fixed.nunique(),len(set(zip(z.B,z.C))),len(set(z.doi1)|set(z.doi2)),len(set((r.fixed,j,u) if r.fixed<j else (j,r.fixed,u) for r in z.itertuples() for j,u in [(r.B,r.doi1),(r.C,r.doi2)])))
print('Subset, n, bracketed at 卤1K, opposite, linear, heat, monotone at nominal T/S, monotone with offsets and fusion stress, plus Cp')
for n,a in [('all',z),('same',z[z.same]),('strict',z[z.strict]),('all temps',b),('first',b.sort_values('temp').drop_duplicates('id')),('last',b.sort_values('temp').drop_duplicates('id',keep='last'))]:
 print(n,len(a),a.rmin.notna().sum(),*a[['opposed','linear','heat','local','bounded','both']].sum())
print('Heat sensitivity cases',z[z['both']].id.tolist())
print('Bounded w/o Cp',z[z.bounded].id.tolist())
print(z[z.id==4342][['r','S','q','min1','max1','min2','max2','Smin','Smax','cp']].T)
print('varying within one triplet',sum(b.groupby('id').opposed.nunique()==2))
loo=[]
for u in sorted(set(z.doi1)|set(z.doi2)):
 a=z[(z.doi1!=u)&(z.doi2!=u)]
 loo.append((u,len(a),a.opposed.sum(),a.linear.sum(),a.bounded.sum(),a.both.sum()))
k=pd.DataFrame(loo,columns=['doi','retained','opposed','linear','bounded','both'])
print('study exclusion',k.iloc[:,1:].min().tolist(),k.iloc[:,1:].max().tolist())
k.to_csv(here/'omissions.csv',index=False)
z.to_csv(here/'representatives.csv',index=False)
# Compare log saturation with a log ratio evaluated on the endpoints of each physical model.
y=x[x.panel.eq('E')&x.temp.isin([-10,0,10,20,25,30,40,50,60])]
s=pd.read_csv(root/'p292/states.csv')
a=s[s.side=='L'].merge(y,on=['id','temp'],validate='m:1')
assert len(a)==114 and len(y)==93
cs=(a.u10-a.u00+a.u11-a.u01)/2
cl=a.u11-a.u00-cs
print('near zero cases');print(a.assign(cs=cs,cl=cl).loc[(cs.abs()<=1e-9)|(cl.abs()<=1e-9),['id','temp','model','cs','cl','S','q','u00','u11']].to_string(index=False)[:920])
def sign(t):
 return np.where(abs(t)<=1e-9,0,np.sign(t))
a['cs']=cs
a['cl']=cl
a['class4']=sign(cs)*sign(cl)
a['class_obs']=sign(a.S)*sign(a.q)
a['match']=a.class4.ne(0)&a.class4.eq(a.class_obs)
counts=a.groupby('model').match.sum()
eligible=a.groupby(['id','temp']).class4.agg(lambda t:(t!=0).all())
joint=a.groupby(['id','temp']).match.all()
print(counts,eligible.sum(),joint.sum(),a[a.tag].groupby(['id','temp']).match.all().sum())
assert sorted(counts)==[18,20,21] and (len(joint),eligible.sum(),joint.sum())==(38,37,6)
assert (z.opposed.sum(),z.heat.sum(),z.bounded.sum(),z.both.sum())==(61,16,15,12)
assert (z.both.sum()==z[z.both].opposed.sum()) and z[z.linear].opposed.all()
a[['model','id','temp','tag','S','q','cs','cl','class4','class_obs','match']].to_csv(here/'matched.csv',index=False)
