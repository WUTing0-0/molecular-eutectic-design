"""Verify dilute comparisons after filtering. Results use 3 sources with repeated solvents."""
from pathlib import Path
import numpy as np,pandas as pd
p=Path(__file__).resolve().parent
v=pd.read_csv(p/'dilution.csv')
assert not set(v.doi)&set(pd.read_csv(p/'exclude.csv').doi)
g=['doi','idB','idC','T','ref']
assert not v.duplicated(g+['sol']).any()
y=v.groupby(g).agg(n=('sol','nunique'),lo=('lo','max'),hi=('hi','min')).query("n>=2").reset_index()
z=y[(y.lo>0)&(y.hi<0)]
print(len(y),y.doi.nunique(),len(y[y.lo>y.hi]),len(z),z.groupby(['idB','idC']).ngroups)
assert (len(y),len(y[y.lo>y.hi]),len(z),z.groupby(['idB','idC']).ngroups)==(179,34,4,1)
print(z[['doi','T','lo','hi']])
t=v[(v['T']==300)&v.doi.str.endswith('08.004')&v.blockB.isin([1,47])&(v.blockC==v.blockB+6)]
assert len(t)==2 and t.lo.max()>0 and t.hi.min()<0
print(t[['blockB','blockC','lo','hi']])
