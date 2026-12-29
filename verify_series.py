from pathlib import Path
import pandas as pd
import numpy as np
d=pd.read_csv(Path(__file__).resolve().parent/'series67.csv')
assert len(d)==120 and np.allclose(d.r-d.S,d.q)
assert (d.lo<=d.q).all() and (d.hi>=d.q).all()
g=d.groupby(['B','C','T','cp']).agg(slo=('slo','min'),shi=('shi','max'),a=('lo','max'),b=('hi','min')).reset_index()
counts=g.assign(resolved=(g.slo*g.shi>0)&(g.a>0)&(g.b<0)).groupby(['B','C','cp']).resolved.sum()
assert counts.loc[(1,0,1)]==counts.loc[(1,2,0)]==5 and counts.loc[(1,2,1)]==0
print(counts)
