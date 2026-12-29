"""Test the ethanol/ethyl acetate and methyl/ethyl acetate contrasts on exactly matched observations."""
from pathlib import Path
import pandas as pd,numpy as np
base=Path(__file__).resolve().parent
root=base.parent
v=pd.read_csv(base/'descriptors.csv').set_index('id')
c=pd.read_csv(root/'p310/contrasts.csv')
s=pd.read_csv(root/'p311/S9B.csv')
k=['idB','idC','doiB','doiC','T','P','method']
c['solname']=v.name.reindex(c.sol).values
d=np.log(1.1/0.9)
def omit(g,u):
 return g[~(g.idB.isin(set(u.idB)|set(u.idC))|g.idC.isin(set(u.idB)|set(u.idC))|g.doiB.isin(set(u.doiB)|set(u.doiC))|g.doiC.isin(set(u.doiB)|set(u.doiC)))]
p=c.pivot(index=k,columns='solname',values='r').reset_index()
out=[]
for key,u in [('all',p),('exclude39',omit(p,s))]:
 for a in ['methanol','ethanol']:
  b='methyl acetate';e='ethyl acetate'
  g=u.dropna(subset=[a,b,e]).copy()
  orient=v.loc[g.idB,'hbd'].values-v.loc[g.idC,'hbd'].values
  g['donor_sign']=np.sign(orient)
  h=g[g.donor_sign!=0].copy()
  h['from_alcohol']=(h[e]-h[a])*h.donor_sign
  h['from_ester']=(h[e]-h[b])*h.donor_sign
  h['alcohol_to_methyl_acetate']=(h[b]-h[a])*h.donor_sign
  cols=['from_alcohol','from_ester','alcohol_to_methyl_acetate']
  z=h.groupby(k[:4])[cols].median().groupby(k[:2]).median().reset_index()
  z['alcohol']=a;z['cohort']=key;out.append(z)
  print(key,a,len(h),len(z),len(set(h.idB)|set(h.idC)),len(set(h.doiB)|set(h.doiC)))
  for m in cols:
   print(m,(z[m]>0).sum(),round(z[m].median(),4),(z[m]>2*d).sum(),(z[m]<-2*d).sum())
  print('both esters',((z.from_alcohol>0)&(z.alcohol_to_methyl_acetate>0)).sum())
  if key=='exclude39':
   for edge in [k[:2],k[2:4]]:
    results=[]
    for one in sorted(set(h[edge[0]])|set(h[edge[1]])):
     a0=h[(h[edge[0]]!=one)&(h[edge[1]]!=one)]
     x=a0.groupby(k[:4])[cols].median().groupby(k[:2]).median()
     results.append([(x.from_alcohol>0).mean(),(x.from_ester>0).mean(),(x.from_alcohol>0).mean()-(x.from_ester>0).mean(),x.alcohol_to_methyl_acetate.median()])
    print('omit',edge,np.min(results,axis=0).round(4),np.max(results,axis=0).round(4))
    pd.DataFrame(results,columns=['from_alcohol_positive','from_ester_positive','difference','to_methyl_median'],index=sorted(set(h[edge[0]])|set(h[edge[1]]))).to_csv(base/('omit_'+a+'_'+edge[0][:-1]+'.csv'),index_label='omitted')
   print('all 3 margins strict',((z.from_alcohol>2*d)&(z.alcohol_to_methyl_acetate>2*d)).sum())
   print('counts',pd.crosstab(z.from_alcohol>0,z.from_ester>0).values.tolist())
pd.concat(out,ignore_index=True).to_csv(base/'paired_controls.csv',index=False,float_format='%.11g')
a=pd.read_csv(base/'responses.csv')
for x in ['methanol','ethanol']:
 h=a[(a.start==x)&(a.end=='ethyl acetate')&(a.cohort=='exclude39')&(a.hbd!=0)]
 z=h[h.hbd*h.logP>0]
 print(x,'disagree n/HBD correct',len(z),(z.hbd*z.dif<0).sum(),'logp on same',len(h),(h.logP*h.dif>0).sum())
 print('small logP gaps',len(h[h.logP.abs()<=1]),(h[h.logP.abs()<=1].hbd*h[h.logP.abs()<=1].dif<0).sum())
