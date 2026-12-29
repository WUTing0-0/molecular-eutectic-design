"""Reconcile the endpoint and four-state tests in S23. Run after boundary_test.py.
python agreement.py [root]. All output files go into the working directory.
"""
from pathlib import Path
import numpy as np,pandas as pd,sys,itertools
root=Path(sys.argv[1] if len(sys.argv)>1 else '.')
x=pd.read_csv(root/'endpoint_replay.csv')
y=pd.read_csv(root/'p314/contrasts.csv')
keys=['id','temp'];tol=1e-9
x=x.merge(y[y.panel=='E'][keys+['fixed','B','C','doi1','doi2','rmin','rmax','Smin','Smax','cp','filled','dL','ok']],on=keys,validate='m:1')
assert len(x)==114 and not x.duplicated(keys+['model']).any()
assert np.allclose(np.log1p(-x.u11)-np.log1p(-x.u00)-x.S,x.q_model)
assert np.allclose(x.r_data-x.S,x.q)
assert (x.dL*x.r_data<0).all()
def sig(z):return np.sign(z)*(abs(z)>tol)
x['A4']=sig(x.cs)*sig(x.cl)
x['Alog']=sig(x.S)*sig(x.q_model)
x['Aobs']=sig(x.S)*sig(x.q)
assert x.Aobs.ne(0).all() and x.Alog.ne(0).all() and (x.A4==x.class4).all()
x['hit4']=x.A4==x.Aobs
x['hitLog']=x.Alog==x.Aobs
x['discrepancy']=x.A4!=x.Alog
x['Sstable']=(x.Smin-x.cp>tol)|(x.Smax+x.cp<-tol)
x['robust']=x.Sstable & ((x.rmin>x.Smax+x.cp+tol)|(x.rmax<x.Smin-x.cp-tol)) & x.rmin.notna() & x.rmax.notna()
x['fusionOnly']=x.Sstable & ((x.r_data>x.Smax+x.cp+tol)|(x.r_data<x.Smin-x.cp-tol))
x['curveOnly']=((x.rmin>x.S+tol)|(x.rmax<x.S-tol)) & x.rmin.notna() & x.rmax.notna()
x['tmH'] = ((x.Smin>tol)|(x.Smax<-tol)) & ((x.r_data>x.Smax+tol)|(x.r_data<x.Smin-tol))
x['pathSensitive']=((sig(x.u10-x.u00)*sig(x.u11-x.u10))!=(sig(x.u11-x.u01)*sig(x.u01-x.u00)))
x['rankHit']=sig(x.r_model)==sig(x.r_data)
x['rankPhysical']=sig(x.S)==sig(x.r_data)
x['err']=abs(x.q_model-x.q)
assert np.allclose(x.err,x.abs_error)
z=x.groupby(keys).agg(fixed=('fixed','first'),B=('B','first'),C=('C','first'),doi1=('doi1','first'),doi2=('doi2','first'),tag=('tag','first'),reference=('Aobs','first'),fourOK=('A4',lambda a:a.ne(0).all()),nFour=('hit4','sum'),nLog=('hitLog','sum'),scaleChange=('discrepancy','sum'),rankHit=('rankHit','sum'),rankPhysical=('rankPhysical','first'),resolved=('robust','first'),curveOnly=('curveOnly','first'),fusionOnly=('fusionOnly','first'),pathChange=('pathSensitive','sum'),tmH=('tmH','first'),r=('r_data','first'),S=('S','first'),q=('q','first'),margin=('q',lambda a:abs(a.iloc[0])),allBrackets=('rmin',lambda a:a.notna().all()),maxErr=('err','max')).reset_index()
assert z.fourOK.sum()==37 and (z.nFour==3).sum()==6 and (z.nLog==3).sum()==7
print('38 tests: resolved, covered, fusion only, curve only',z[['resolved','allBrackets','fusionOnly','curveOnly']].sum().to_dict())
a=z[z.fourOK]
print('37: triplets, A, studies',a.id.nunique(),a.fixed.nunique(),len(set(a.doi1)|set(a.doi2)))
print(pd.crosstab(a.nFour,a.nLog))
print('class',pd.crosstab(a.reference,a.nFour))
print('expected labels',pd.crosstab(a.tag,a.nFour))
print('37',a[['resolved','allBrackets','fusionOnly','curveOnly']].sum().to_dict())
print('3 match vs shared fails',pd.crosstab(a.rankHit,a.nFour))
print('scale flips, path sensitivity',a.scaleChange.sum(),a.pathChange.sum(),(a.scaleChange>0).sum(),(a.pathChange>0).sum())
m=x.merge(a[keys],on=keys)
print('classification scale',pd.crosstab(m.hit4,m.hitLog))
print('all hits',m.groupby('model')[['hit4','hitLog','rankHit','discrepancy','pathSensitive']].sum())
print('margin median abs q',a.margin.median())
print('source groups',a.groupby(['doi1','doi2']).agg(n=('id','size'),n_id=('id','nunique'),joint=('nFour',lambda s:(s==3).sum()),lg=('nLog',lambda s:(s==3).sum())))
a=a.copy()
a['belowMedian']=a.margin<=a.margin.median()
for k,s in a.groupby('belowMedian'):
 t=m.merge(s[keys],on=keys)
 print(k,len(s),s.nFour.eq(3).sum(),s.nLog.eq(3).sum(),t.hit4.sum(),t.hitLog.sum(),t.err.median(),s.margin.median(),t.rankHit.sum())
print('baseline rank',a.rankPhysical.sum(), 'rank agree all',a.rankHit.eq(3).sum())
print('strong sign inversions', (m.err<m.q.abs()).sum(),(m.err>=m.q.abs()).sum())
print('source sensitivity',min(a[a.doi1.ne(s)&a.doi2.ne(s)].nFour.eq(3).mean() for s in set(a.doi1)|set(a.doi2)),max(a[a.doi1.ne(s)&a.doi2.ne(s)].nFour.eq(3).mean() for s in set(a.doi1)|set(a.doi2)))
assert (a.nFour.value_counts().sort_index().tolist()==[3,17,11,6] and a.rankHit.eq(3).sum()==30)
assert a.allBrackets.sum()==32 and a.scaleChange.sum()==25 and a.pathChange.sum()==3
assert np.allclose(m.r_model-m.S,m.q_model)
print('bracketed',a[a.allBrackets][['curveOnly','tmH','fusionOnly','resolved']].sum())
print('joint by S sign and by rank',pd.crosstab(a.rankPhysical,a.nFour))
print('endpoint reference and model relation',pd.crosstab(m.Aobs,m.Alog))
print('q sign bias',pd.crosstab(m.model,sig(m.q_model)))
print('model vs reference',pd.crosstab(m.Aobs,m.A4))
print('ofs',m.groupby('model')[['q','q_model','err']].median())
z.to_csv('joint_cases.csv',index=False,float_format='%.12g',lineterminator='\n')
m[['model','id','temp','A4','Alog','Aobs','hit4','hitLog','discrepancy','pathSensitive','rankHit','err','q_model','r_model','q','r_data','S']].to_csv('scale_check.csv',index=False,float_format='%.12g',lineterminator='\n')
