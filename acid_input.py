"""Optional: python acid_input.py 1660341.pdf
Reads Tables S3-S5 reprinted in the TUM thesis. PyMuPDF is only needed for extraction.
Writes derived contrasts, not input tables. Rows ordered by carbon number.
"""
import pymupdf as pdf,sys,re,itertools
from math import log
import pandas as pd,numpy as np
p=pdf.open(sys.argv[1])
tables={};raw=[]
for i,n in enumerate((8,10,12)):
 s=' '.join(p[94+i].get_text().split())
 assert s.startswith('Table S'+str(3+i)) and ['caprylic','capric','lauric'][i]+' acid' in s
 rows=re.findall(r'(0\.\d{4}) (\d{3}\.\d{2}|–) (?:\d{3}\.\d{2}|–) (?:\d{3}\.\d{2}|–)',s)
 assert len(rows)==[18,18,9][i]
 for h in range(len(rows)//9):
  part=rows[h*9:(h+1)*9]
  assert sum(t=='–' for x,t in part)==1
  raw.extend((n,float(x),float(t)) for x,t in part if t!='–')
  j=next(k for k,(_,t) in enumerate(part) if t=='–')
  assert j==4+i
  left=np.array(part[j+1:],float);right=np.array(part[:j][::-1],float)
  assert np.all(np.diff(right[:,1])>0) and np.all(np.diff(left[:,1])>0)
  tables[n,h+1]=(right,np.column_stack([1-left[:,0],left[:,1]]))
def at(z,t):
 x,y=z.T
 if not y[0]<t<y[-1]:return None
 if y[0]<t-1<t+1<y[-1]:
  return np.interp(t,y,x),x[np.searchsorted(y,t-1,'right')-1],x[np.searchsorted(y,t+1,'left')]
 return np.interp(t,y,x),np.nan,np.nan
assert len(raw)==40
if len(sys.argv)>2:
 reg=pd.read_csv(sys.argv[2])
 reg=reg[(reg.source=='10.1016/j.molliq.2020.113667') & reg.envelope & reg.A.str.startswith('NOOL')]
 K={'WWZ':8,'GHV':10,'POU':12}
 observed=[(K[z.B[:3]],1-z.xA,z.observed_K) for z in reg.itertuples() if z.B[:3] in K]
 assert len(observed)==4 and sum(any(n==m and abs(x-y)<1.e-6 and abs(t-u)<1.e-4 for m,y,u in observed)for n,x,t in raw)==4
 print('Existing records at identical source, x and T',len(observed))
out=[]
for ((n1,b1),x),((n2,b2),y) in itertools.combinations(tables.items(),2):
 if n1==n2:continue
 for t in range(-10,61):
  K=t+273.15
  if K>=min({8:288.,10:303.9,12:316.6}[n1],314.6):continue
  for j in (0,1):
   u,w=at(x[j],K),at(y[j],K)
   if u is None or w is None:continue
   if j: u,w=w,u # fixed partner log x(old)/x(new)
   out.append((n1,n2,b1,b2,t,['acid','fixed'][j],log(w[0]/u[0]),log(w[1]/u[2]),log(w[2]/u[1])))
d=pd.DataFrame(out,columns='B_n C_n blockB blockC temp arm log_ratio lo hi'.split())
print(d.groupby(['B_n','C_n','arm']).log_ratio.agg(['count','min','max']))
d.to_csv('acid_inputs.csv',index=False,float_format='%.13g',lineterminator='\n')
