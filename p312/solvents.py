"""From the repository root run python p312/solvents.py. Tables use natural log ratios."""
from pathlib import Path
import numpy as np,pandas as pd
base=Path(__file__).resolve().parent
root=base.parent
v=pd.read_csv(base/'descriptors.csv').set_index('id')
v['density']=v.tpsa/v.heavy
c=pd.read_csv(root/'p310/contrasts.csv')
s=pd.read_csv(root/'p311/S9B.csv')
k=['idB','idC','doiB','doiC','T']
assert len(c)==55464 and len(s)==169
t=s[s.category=='preserved']
d=np.log(1.1/0.9)
assert c.groupby(k).P.nunique().max()==c.groupby(k).method.nunique().max()==1
c['solname']=v.name.reindex(c.sol).values
assert not c.solname.isna().any()
m=c.merge(t[k],on=k,validate='m:1')
m['sg']=np.sign(m.S)
m['aligned']=m.sg*m.r
m['effect']=m.sg*(m.r-m.S)
m['margin']=m.aligned-d
m['side']=np.select([m.aligned-d > np.maximum(m.lo.abs(),m.hi.abs()),m.aligned+d < np.minimum(m.lo.abs(),m.hi.abs())],['reinforce','offset'],'unresolved')
assert m.margin.min()>0
assert (m.groupby(k).side.agg(lambda f: {'reinforce','offset'}<=set(f))).all()
def out(z,n):z.to_csv(base/n,index=False,float_format='%.11g')
out(m[k+['P','method','sol','solname','S','lo','hi','r','aligned','effect','side','margin']].sort_values(k+['sol']),'matched65.csv')
records=[]
for (b,e),g in m.groupby(k[:2]):
 assert g.sg.nunique()==1
 a,l=(e,b) if g.sg.iloc[0]>0 else (b,e)
 hi,lo=v.loc[a],v.loc[l]
 # Representative within-group example: most solvents, then closest to 298.15 K, then stable key.
 y=g.groupby(k).size().reset_index(name='n')
 y['distance']=(y['T']-298.15).abs()
 w=y.sort_values(['n','distance']+k,ascending=[False,True]+[True]*5).iloc[0]
 h=g[(g['T']==w['T'])&(g.doiB==w.doiB)&(g.doiC==w.doiC)]
 neg=h[h.side=='offset'].sort_values(['effect','sol']).iloc[0]
 pos=h[h.side=='reinforce'].sort_values(['effect','sol'],ascending=[False,True]).iloc[0]
 records.append(dict(preferred=hi['name'],other=lo['name'],id_high=a,id_low=l,groups=len(y),T=w['T'],P=neg.P,method=neg.method,n_solvents=len(h),absS=abs(neg.S),offset=neg.solname,q_offset=neg.effect,reinforce=pos.solname,q_reinforce=pos.effect,smallest_gap=g.aligned.min(),delta_HBD=hi.hbd-lo.hbd,delta_HBA=hi.hba-lo.hba,delta_cLogP=hi.logP-lo.logP,delta_TPSA=hi.tpsa-lo.tpsa,source_high=w.doiC if e==a else w.doiB,source_low=w.doiB if e==a else w.doiC))
r=pd.DataFrame(records)
assert len(r)==12 and r.groups.sum()==65
out(r,'cases12.csv')
print('12 pairs, 65 groups, solvents and contributing values',m.sol.nunique(),len(m))
print('preferred - other: smaller donor count, equal, more',[(np.sign(r.delta_HBD)==i).sum() for i in [-1,0,1]])
print('recurrence',r.other.value_counts().head(2).to_dict(),'distinct solutes',len(set(t.idB)|set(t.idC)))
print('minimum aligned ratio',m.aligned.min(),'minimum margin',m.margin.min())
def omit(g,u):
 return g[~(g.idB.isin(set(u.idB)|set(u.idC))|g.idC.isin(set(u.idB)|set(u.idC))|g.doiB.isin(set(u.doiB)|set(u.doiC))|g.doiC.isin(set(u.doiB)|set(u.doiC)))]
def collapse(g):
 tmp=g.groupby(k[:4],as_index=False).dif.median()
 f=tmp.groupby(k[:2],as_index=False).dif.median()
 for col in ['logP','density','hbd','mw']:
  f[col]=v[col].reindex(f.idC).values-v[col].reindex(f.idB).values
 return f
switches=[('methanol','ethyl acetate'),('ethanol','ethyl acetate'),('methanol','ethanol'),('methanol','n-butanol'),('methyl acetate','ethyl acetate'),('n-propanol','isopropanol')]
scores=[]; pairs=[]; covered=[]
for a,b in switches:
 z=c[c.solname==a].merge(c[c.solname==b],on=k+['P','method'],validate='1:1')
 z['dif']=z.r_y-z.r_x
 covered.append(z[k])
 for cohort,h in [('all',z),('exclude12',omit(z,t)),('exclude39',omit(z,s)),('excludeTwo',z[~z.idB.isin(r.other.value_counts().head(2).index.map(dict(zip(r.other,r.id_low))))&~z.idC.isin(r.other.value_counts().head(2).index.map(dict(zip(r.other,r.id_low))))])]:
  f=collapse(h)
  pairs.append(f.assign(start=a,end=b,cohort=cohort))
  # Compare higher calculated logP, lower polar fraction, fewer donors, higher mass.
  for col,sign in [('logP',1),('density',-1),('hbd',-1),('mw',1)]:
   p=f[f[col].abs()>1.e-10].copy()
   p['oriented']=p.dif*np.sign(p[col])*sign
   ok=p.oriented>0
   robust=p.oriented.abs()>2*d
   cor=p.oriented>2*d
   # A deterministic maximum-free greedy subset. No re-use of any associated report or solute.
   src={x:set(q.doiB)|set(q.doiC) for x,q in h.groupby(k[:2])}
   chosen=[];used=set()
   for a1,a2,val in p[k[:2]+['oriented']].itertuples(index=False,name=None):
    ids={a1,a2}|src[(a1,a2)]
    if used.isdisjoint(ids):used.update(ids);chosen.append(val)
   # Leave out every pair involving each report, even if a second study exists.
   delete=[]
   for ref in set(h.doiB)|set(h.doiC):
    mask=np.array([ref not in src[j] for j in p[k[:2]].itertuples(index=False,name=None)],bool)
    if mask.any():delete.append(ok.to_numpy()[mask].mean())
   scores.append(dict(start=a,end=b,cohort=cohort,metric=col,groups=len(h),pairs=len(f),eligible=len(p),matched=int(ok.sum()),fraction=ok.mean(),median=p.oriented.median(),bounded=int(robust.sum()),matched_bounded=int(cor.sum()),omission_min=min(delete),omission_max=max(delete),disjoint=len(chosen),matched_disjoint=int((np.array(chosen)>0).sum())))
out(pd.concat(pairs,ignore_index=True),'responses.csv')
sc=pd.DataFrame(scores)
out(sc,'scores.csv')
print('distinct tested pairs',len(pd.concat(covered).drop_duplicates(k[:2])))
print(sc.query("cohort=='exclude39' and metric=='hbd'")[['start','end','eligible','matched','median','bounded','matched_bounded','omission_min','omission_max','disjoint','matched_disjoint']].round(3).to_string(index=False))
print('panels scored',len(sc))
