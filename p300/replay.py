"""Replay O-methylation contrasts from derived quantities. No fitted parameters."""
from pathlib import Path
import numpy as np
import pandas as pd

base = Path(__file__).resolve().parent
a = pd.read_csv(base / 'solvent_edits.csv')
b = pd.read_csv(base / 'solid_contrasts.csv')
keys = ['position','K']
assert not a.duplicated(keys+['solvent']).any()
assert len(a) == 33 and a.records.sum() == 50
assert (a.r_min<=a.r_max).all()
z = a.merge(b,on=keys,how='left')
assert z.S.notna().all()
def classify(lo,hi,left,right):
    return np.select([(lo>0)&(left>hi),(lo>0)&(right<lo)],['reinforce','oppose'],default='unresolved')
def stress(error, cp):
    # Relative shifts to each measured x, independent bounds on each liquid-minus-solid heat capacity
    radius=np.log((1+error)/(1-error))
    lo=z.S-cp*z.cp_scale
    hi=z.S+cp*z.cp_scale
    s=z.assign(lo=lo,hi=hi,qmin=z.r_min-radius-hi,qmax=z.r_max+radius-lo)
    tab=s.groupby(keys+['solvent']).agg(Slo=('lo','min'),Shi=('hi','max'),qlo=('qmin','min'),qhi=('qmax','max'),rmin=('r_min','min'),rmax=('r_max','max')).reset_index()
    tab['effect']=classify(tab.Slo,tab.Shi,tab.rmin-radius,tab.rmax+radius)
    print('error bound',error,'heat capacity bound',cp)
    print(tab.groupby(keys+['effect']).size())
    print(tab[tab.K>300].round(4).to_string(index=False))
    return tab
t=stress(0,0)
u=stress(.10,0)
v=stress(.10,25)
w=stress(.10,50)
p=t[(t.position==4)&(t.K==303.15)].set_index('solvent')
diff=p.loc['Benzene','rmin']-p.loc['Tetrahydrofuran','rmin']
bound=2*np.log(1.1/0.9)
print('Benzene minus THF and independent 10% perturbation bounds',diff,diff-bound,diff+bound)
assert abs(diff-4.830949)<1e-6
assert (t[t.K<300].rmax<0).all()
assert (t.Slo>0).all()
assert (u[u.K<300].effect=='oppose').all()
assert t.effect.value_counts().to_dict()=={'oppose':30,'reinforce':3}
assert u.effect.value_counts().to_dict()=={'oppose':29,'reinforce':3,'unresolved':1}
assert w.effect.value_counts().to_dict()=={'oppose':16,'reinforce':2,'unresolved':15}
for t0 in (t,u,v,w):
    para=t0[(t0.position==4)&(t0.K==303.15)].set_index('solvent')
    assert para.loc['Benzene','qlo']>0 and para.loc['Tetrahydrofuran','qhi']<0
assert (v.effect==w.effect).all()
assert len(t[t.K>300])==6 and a[a.K>300].records.sum()==6
