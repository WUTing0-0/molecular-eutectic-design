"""Additional sensitivity analysis for Section S21. Run from this folder with Python, pandas and NumPy."""
from pathlib import Path
import numpy as np,pandas as pd
folder=Path(__file__).resolve().parent
root=folder.parent

x=pd.read_csv(root/'p310/contrasts.csv')
k=['idB','idC','doiB','doiC','T']
def show(label,d):
 print(label,'groups',len(d),'pairs',d.groupby(k[:2]).ngroups,'reports',len(set(d.doiB)|set(d.doiC)))
for e in [.10,.20]:
 z=x.copy() if e==.10 else x[x.stress20==1].copy()
 d=np.log((1+e)/(1-e))
 z['plus']=(z.r-d>z.hi)&(z.lo*z.hi>0)
 z['minus']=(z.r+d<z.lo)&(z.lo*z.hi>0)
 y=z.groupby(k).agg(S=('S','first'),p=('plus','any'),n=('minus','any'),low=('r','min'),high=('r','max'),m=('r','size')).reset_index()
 selected=y[y.p&y.n]
 print('e',e);show('selected',selected)
 same=selected[selected.low*selected.high>0]
 stayed=selected[(selected.high < -d)|(selected.low > d)]
 show('same at central values',same)
 show('same even at extremes',stayed)
 t=z[z.plus].merge(z[z.minus],on=k,suffixes=('p','n'))
 assert t.groupby(k).ngroups==len(selected)
 u=t.groupby(k[:4]+['solp','soln'])['T'].nunique().reset_index()
 print('same two solvents, >1 T',u[u['T']>=2].groupby(k[:2]).ngroups)
 v=selected.groupby(k[:4]).size().reset_index(name='n')
 samples=[]
 for g in [selected,stayed]:
  a=g.drop_duplicates(k[:4])
  losses=[a[(a.doiB!=i)&(a.doiC!=i)].groupby(k[:2]).ngroups for i in (set(a.doiB)|set(a.doiC))]
  print('pairs after removal of one source',min(losses),max(losses))
  print('disjoint by solute + study')
  used=set();sel=[]
  for r in g.groupby(k[:4]).size().reset_index(name='n').sort_values(['n']+k[:4],ascending=[False,True,True,True,True]).itertuples(index=False):
   if not used.intersection(r[:4]):
    used.update(r[:4]);sel.append(r)
  print('greedy count',len(sel));samples.append(set(t[:2] for t in sel))
 print('overlap with greedy subset',len(samples[0]&set(stayed[k[:2]].itertuples(index=False,name=None))))
 if e==.1:
  assert (len(selected),len(same))==(169,74)
  ids=stayed[k].copy()
  da=stayed[stayed.doiB.str.endswith('0c00655')];print('diamine',da['T'].values)
  print('papers in subset',len(set(stayed.doiB)|set(stayed.doiC)))

  strict=set(stayed[k[:2]].itertuples(index=False,name=None))
  all_disjoint=samples[0]
  assert len(strict)==12 and len(all_disjoint)==12 and len(strict&all_disjoint)==4
  allrows=selected.copy()
  allrows['oriented_min']=np.where(selected['S']>0,selected.low,-selected.high)
  allrows['category']=np.select([allrows.oriented_min>d,allrows.oriented_min < -d],['preserved','reversed'],'unresolved')
  allrows['in_greedy12']=[k in all_disjoint for k in zip(allrows.idB,allrows.idC)]
  allrows['in_preserved12']=[k in strict for k in zip(allrows.idB,allrows.idC)]
  print(allrows.category.value_counts().to_dict())
  assert (allrows.oriented_min>d).sum()==65
  allrows.sort_values(['oriented_min']+k).to_csv(folder/'S9B.csv',index=False)
  da=x[(x.doiB.str.endswith('0c00655')) & (x.doiC.str.endswith('1c00062')) & (x['T']==298.15)].sort_values('r').copy()
  assert len(da)==11 and da.r.max()+d<0
  print(da.sol.str[:14].to_list())
  da.to_csv(folder/'S9A.csv',index=False)
