"""Offline verification of the derived examples. See external.py for raw XML reconstruction."""
import pandas as pd, numpy as np
a=pd.read_csv('triolein_check.csv')
assert len(a)==10 and a.bracket.all() and np.allclose(a.r-a.S,a.q)
assert (a.rawlo<=a.rlow).all() and (a.rawhi>=a.rhigh).all()
a['reinforce']=a.S*a.q>0
a['partial']=~a.reinforce & (a.r*a.S>0)
for k in ['nominal','thermal','cp','brackets']:
    cp=a.cp if k in ('cp','brackets') else 0
    rlo,rhi=(a.rawlo,a.rawhi) if k=='brackets' else (a.rlow,a.rhigh)
    slo,shi=a.Slow-cp,a.Shigh+cp
    a[k]=((slo>0)|(shi<0)) & ((rlo>shi)|(rhi<slo))
    if k=='nominal': a[k]=(a.S*a.q!=0)
print(a[['B','C','T_K','r','S','q','reinforce','partial','thermal','cp','brackets']].to_string(index=False))
b=pd.read_csv('liquid_check.csv')
assert ((b.low<=b.logRatio)&(b.logRatio<=b.high)).all()
b['clear']=(b.low>0)|(b.high<0)
print(b[b.partner_x==.5].to_string(index=False))
print(b.groupby(['reference','species','setB','setC','T_K']).clear.agg(['sum','size']))
print(len(b),b.clear.sum())

assert [int(a[k].sum()) for k in ['reinforce','partial','thermal','cp','brackets']]==[6,2,6,5,0]
assert list(b.groupby('reference').size())==[16,41] and list(b.groupby('reference').clear.sum())==[0,33]
assert b[b.partner_x==.5].clear.sum()==4
