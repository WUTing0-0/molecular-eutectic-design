"""Optional Section S24 restriction using only values in independent_checks.py."""
import pandas as pd
from pathlib import Path
import runpy
p=Path(__file__).resolve().parent
s=runpy.run_path(str(p/'independent_checks.py'))
f=s['fus']
d=pd.read_csv(p/'p319'/'acid_branch.csv')
for level,n,k in [('listed',17,7),('heat',17,2),('stress',11,0)]:
 z=d[(d.crossing=='bracket')&(d.fusion==level)].copy()
 z['eligible']=z.apply(lambda r:r.temp_C+274.15 < min(m for acid in [r.B,r.C] for m,h in f[acid])-(2 if level=='stress' else 0),axis=1)
 assert z.eligible.sum()==n and z.loc[z.eligible,'direction'].eq('partial').sum()==k
 print(level,k,n)
