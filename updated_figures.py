from pathlib import Path
import os,sys,subprocess,hashlib,shutil
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
base=Path(__file__).resolve().parent
os.chdir(base/'updated')
out=base/'results'/'P184'
out.mkdir(parents=True,exist_ok=True)
for line in Path('SHA256SUMS').read_text().splitlines():
 digest,name=line.split('  ')
 if hashlib.sha256(Path(name).read_bytes()).hexdigest()!=digest:raise ValueError(name)
subprocess.run([sys.executable, 'P184verify.py'],check=True)
for i,j in [(2,'2'),(3,'3'),(5,'S1')]:
 for ext in ['png','pdf']:
  shutil.copyfile(out.parent/f'Figure{i}.{ext}',out/f'Figure{j}.{ext}')
from pathlib import Path
import numpy as np,pandas as pd
d=pd.read_csv('P168all.csv.gz').query('cross').copy()
d['gain']=d.obs*np.sign(d.T0-d.T1);d['margin']=np.minimum(abs(d.T0-273.15-d.temp),abs(d.T1-273.15-d.temp))
def ci(x):
 y=x.groupby(level=0).agg(['sum','size']).values
 w=y[np.random.default_rng(177).integers(len(y),size=(5000,len(y)))].sum(1)
 return np.percentile(100*w[:,0]/w[:,1],[2.5,97.5])
rows=[]
for label,g in [('All',d),('Same DOI',d[d.doi1==d.doi2]),('Margin > 2 K',d[d.margin>2]),('Margin > 5 K',d[d.margin>5]),*d.groupby('temp')]:
 for eps in [.02,.05,.10]:
  h=g[g.gain.abs()>=eps-1e-10].set_index('fixed')
  v=h.gain.gt(0)
  rows.append([label,eps,len(g),len(v),v.sum(),100*v.mean(),100*v.groupby(h.id).mean().mean(),100*v.groupby(level=0).mean().mean(),*ci(v)])
s=pd.DataFrame(rows,columns='set threshold all resolved wider score substitution fixed lo hi'.split())
print(s.iloc[:10].round(2).to_string(index=False));s.to_csv(out/'P177cross.csv',index=False)
z=pd.read_csv('P175offers.csv.gz')
rows=[]
for pool,g in z.groupby('pool'):
 if pool=='Expanded':continue
 p=g.set_index(['a','T']);c=p[p.method=='C'].sort_index()
 for m in ['i','U','H','S','Rank']:
  j=p[p.method==m].sort_index()
  assert c.index.equals(j.index)
  q=c.known&j.known
  v=(c.validated.astype(int)-j.validated.astype(int))[q]
  rows.append([pool,m,(c.issue&j.issue).sum(),len(v),v.index.get_level_values(0).nunique(),c.validated[q].sum(),j.validated[q].sum(),(v==1).sum(),(v==-1).sum(),100*v.mean(),*ci(v)])
u=pd.DataFrame(rows,columns='pool vs issued checked anchors common other wins losses diff lo hi'.split())
print(u.query("pool=='All' or vs=='Rank'").round(2).to_string(index=False));u.to_csv(out/'P177paired.csv',index=False)
print(d.margin.describe(),np.max(abs(d.margin-np.minimum(abs(d.T0-273.15-d.temp),abs(d.T1-273.15-d.temp)))))


stats=z[z.pool=='All'].groupby('method').agg(issued=('issue','sum'),checked=('known','sum'),hit=('validated','sum')).loc[['i','U','H','S','C','Rank']]
stats.to_csv(out/'recommendations.csv')
import matplotlib.pyplot as plt,numpy as np,pandas as pd
from pathlib import Path
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.4,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
a=pd.read_csv('P168all.csv.gz').dropna(subset='u2').query('abs(obs)>=0.05-1e-10')
def score(x):return 50+50*np.sign(a.obs)*np.where(abs(x)>1e-8,np.sign(x),0)
u=score(a.u2);s=score(a.Sat);tie=a.Sat.abs()<1e-8
fig,(l,r)=plt.subplots(1,2,figsize=(7.05,2.9),layout='constrained',width_ratios=[1.17,1])
for j,(d,name,color) in enumerate([(s,'Ideal','#37577b'),(u,'U2','#00796b')]):
 vals=[d[tie].mean(),d[~tie].mean()]
 bars=l.bar(np.arange(2)+(j-.5)*.34,vals,.32,color=color,label=name)
 l.bar_label(bars,fmt='%.2f',padding=2,fontsize=9)
l.set(xticks=[0,1],xticklabels=['Equal limits\n334 contrasts','Distinct limits\n2,720 contrasts'],ylabel='Direction score (%)',ylim=(0,114),yticks=range(0,101,20))
l.legend(loc='upper left',ncol=2,frameon=False,bbox_to_anchor=(.03,-.24))
r.axvline(0,c='0.5',ls=':',lw=1)
for j,mask in enumerate([tie,~tie]):
 d=(u-s)[mask];x=d.groupby(a.fixed).agg(['sum','size']).to_numpy()
 b=x[np.random.default_rng(184).integers(len(x),size=(5000,len(x)))].sum(1)
 lo,hi=np.percentile(b[:,0]/b[:,1],[2.5,97.5])
 r.plot([lo,hi],[j,j],lw=2,color='#37577b');r.scatter(d.mean(),j,color='#00796b',s=30,zorder=4)
 r.text(d.mean(),j-.17,f'{d.mean():+.2f}',ha='center')
r.set(yticks=[0,1],yticklabels=['Equal','Distinct'],xlim=(-8,39),ylim=(1.5,-.7),xlabel='U2 − ideal (percentage points)')
for ax,title in [(l,'a   Ranking by saturation limit'),(r,'b   Paired score differences')]:
 ax.set_title(title,loc='left',fontweight='bold',fontsize=10.5)
for ext in ['pdf','png']:fig.savefig(out/('Figure4.'+ext),dpi=600)
plt.close(fig)
import matplotlib.pyplot as plt,pandas as pd,numpy as np
from pathlib import Path
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.3,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
blue,green,red='#385477','#00786e','#B04B21'
def save(n):
 for e in ['pdf','png']:fig.savefig(out/(n.replace('F','Figure')+'.'+e),dpi=500)
 plt.close(fig)
def panel(ax,t):ax.set_title(t,loc='left',weight='bold',fontsize=10,pad=9)
fig,axes=plt.subplots(1,3,figsize=(7.1,2.67),width_ratios=[1.2,1,1.2],layout='constrained')
a,b,c=axes
d=pd.read_csv('../data/menthol.csv')
q=pd.read_csv('../data/fusion.csv').iloc[0]
x=np.linspace(.1,.9,501)
y=np.maximum(1/(1/q.TmA-8.314462618/q.HA*np.log(x)),1/(1/q.TmB-8.314462618/q.HB*np.log(1-x)))-273.15
a.plot(x,y,'--',color=blue,label='Ideal');a.plot(d.x,d.T_K-273.15,'o-',color=green,ms=3,label='Measured')
a.axhline(0,color='k',lw=.65);a.set(xlabel='Menthol mole fraction',ylabel='Liquidus (°C)',xlim=(.1,.9),xticks=[.2,.4,.6,.8]);a.legend(frameon=False,fontsize=9)
panel(a,'a   Liquidus');panel(b,'b   At 0 °C');panel(c,'c   Resolved contrasts')
for j,(l,r,n,col) in enumerate([(.421,.569,'Measured',green),(.320,.460,'Ideal',blue)]):
 b.plot([l,r],[j,j],lw=10,c=col,solid_capstyle='butt');b.plot(np.mean([l,r]),j,'|',color='white',ms=10);b.text(l,j+.15,n,color=col)
for value in [.4,.5]:b.axvline(value,c='0.55',lw=.7,ls=':',zorder=0)
b.set(xlim=(.29,.61),xticks=[.3,.4,.5,.6],ylim=(-.5,1.7),yticks=[],xlabel='Menthol mole fraction');b.spines['left'].set_visible(False)
s=pd.read_csv(out/'P177cross.csv').query('threshold==0.05').iloc[4:]
i=np.arange(len(s));c.hlines(i,s.lo,s.hi,color=blue);c.scatter(s.score,i,color=green,s=20);c.set(yticks=i,yticklabels=s.set,xlim=(78,101),xlabel='Wider with lower $T_m$ (%)',ylabel='Temperature (°C)');c.invert_yaxis()
save('F1')
fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3),layout='constrained',width_ratios=[1.12,1])
panel(a,'a   Outcomes across 801 tasks');panel(b,'b   Matched tasks only')
s=stats;y=np.arange(6)
for v,l,c,start in [(s.hit,'Supported',green,0),(s.checked-s.hit,'Miss',red,s.hit),(s.issued-s.checked,'Unknown','#c1ccdc',s.checked)]:
 a.barh(y,v,left=start,color=c,label=l,height=.6)
for j,(v,w) in enumerate(zip(s.hit,s.issued)):a.text(w+6,j,f'{v}/{w}',va='center',fontsize=9)
a.set(yticks=y,yticklabels=['Ideal','U2','HANNA','COSMO-SAC','Common','Common + ML'],xlim=(0,610),xlabel='Recommendations');a.invert_yaxis();a.legend(fontsize=7.6,frameon=False,ncol=3,loc='lower center',bbox_to_anchor=(.48,-.43),columnspacing=.9,handlelength=1)
s=pd.read_csv(out/'P177paired.csv').query("pool=='All'")
b.axvline(0,c='0.5',lw=.8,ls='--')
for j,row in enumerate(s.itertuples()):
 b.plot([row.lo,row.hi],[j,j],lw=1.7,c=blue);b.scatter(row.diff,j,c=green,zorder=3,s=22);b.text(4.55,j,str(row.checked),va='center',fontsize=9)
b.set(yticks=np.arange(5),yticklabels=['Ideal','U2','HANNA','COSMO-SAC','Common + ML'],xlim=(-1.5,5.65),xticks=[-1,0,1,2,3,4],xlabel='Common − comparator (pp)');b.invert_yaxis();b.text(.48,-.32,'Numbers give matched task counts',transform=b.transAxes,ha='center',fontsize=9)
save('F5')
fig,ax=plt.subplots(figsize=(3.25,1.65),layout='constrained')
for i,(label,l,r,color) in enumerate([('A + B',.24,.68,blue),('A + C',.05,.68,green)]):
 ax.plot([l,r],[1-i]*2,lw=10,solid_capstyle='butt',color=color);ax.text(.73,1-i,label,va='center')
ax.plot([.68,.68],[-.3,1.3],c=blue,ls=':',lw=1);ax.annotate('',(.05,.5),(.24,.5),arrowprops={'arrowstyle':'->','color':red})
ax.set(xlim=(0,1),ylim=(-.45,1.5),yticks=[],xticks=[0,1],xlabel='Mole fraction of A');ax.set_title('Which partner widens the liquid range?',fontsize=9,weight='bold');ax.spines['left'].set_visible(False)
save('TOC')
from pathlib import Path
import numpy as np,pandas as pd,matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.2,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
n=pd.read_csv('P181abs.csv').query("mode=='direct' and family=='Nitrile'")
v=pd.read_csv('P183temp.csv')
fig,ax=plt.subplots(2,2,figsize=(7.1,5.4),layout='constrained')
for a,t in zip(ax.flat,['a   Saturated solute mole fraction','b   Model attribution by substitution','c   Ideal widths on shared spans','d   Thymol contrasts at 50 °C']):
 a.set_title(t,loc='left',weight='bold',fontsize=9.3);a.set_axisbelow(True);a.grid(axis='x',alpha=.15)
a,b,c,d=ax.flat
blue,orange,green,gray='#285779','#bf5229','#00786e','#9aa7b0'
a.plot([0,.8],[0,.8],':',color='0.35')
for m,col,mark in [('H',green,'o'),('S',orange,'^')]:
 g=n[n.model==m]
 a.scatter(-g.obs,-g.pred,marker=mark,color=col,label='HANNA' if m=='H' else 'COSMO-SAC',s=17,alpha=.8)
a.set(xlabel='Measured decrease',ylabel='Predicted decrease',xlim=(-.02,.8),ylim=(-.02,.8))
a.legend(frameon=False)
y=np.arange(6)
lab=['3-Pyridyl','4-Pyridyl','4-Nitrophenyl']
o=['N#Cc1cccnc1','N#Cc1ccncc1','N#Cc1ccc([N+](=O)[O-])cc1']
w=n.groupby(['old','model'])[['solid','liquid']].mean().reindex([(k,m) for k in o for m in ['H','S']])
b.barh(y-.16,w.solid,.30,color=blue,label='Solid');b.barh(y+.16,w.liquid,.30,color=orange,label='Liquid');b.axvline(0,lw=.6,c='k')
b.set_yticks(y,[i+'  '+m for i in lab for m in ['H','S']]);b.invert_yaxis();b.set_xlabel('Mean signed contribution');b.legend(loc='upper left',bbox_to_anchor=(0,-.2),ncol=2,frameon=False)
c.barh([0,1],[100*52/117,100*30/2140],color=[orange,green],height=.5)
c.set(yticks=[0,1],yticklabels=['Equal','Distinct'],xlim=(0,61),xlabel='Reversals (%)');c.invert_yaxis()
for j,(r,t) in enumerate([(52,117),(30,2140)]):c.text(100*r/t+1,j,f'{r}/{t}',va='center')
g=v.query("pool=='thy' and case=='base'").set_index(['axis','model'])
for j,(axis,label,color) in enumerate([('P182edges.csv','Measured span',green),('P182whole.csv','Full axis',blue)]):
 q=g.loc[axis].loc[['U','H','S']]
 d.barh(np.arange(3)+(j-.5)*.33,q.predicted,.3,label=label,color=color)
d.set(yticks=np.arange(3),yticklabels=['U2','HANNA','SAC'],xlabel='Mean predicted width change')
d.axvline(0,lw=.7,c='k');d.invert_yaxis();d.legend(loc='upper left',bbox_to_anchor=(-.12,-.2),frameon=False,ncol=2)
for ext in ['png','pdf']:fig.savefig(out/('FigureS3.'+ext),dpi=500)

plt.close(fig)
n=n[n.model=='H'].copy();n['change']=-n.obs
fig,(ax,bx)=plt.subplots(1,2,figsize=(7.1,2.84),layout='constrained')
plt.rcParams['pdf.fonttype']=42
for j,(a,t) in enumerate(zip([ax,bx],['a   Resolved width comparisons','b   Saturation of the substituted solute'])):
 a.spines[['right','top']].set_visible(False);a.set_title(t,loc='left',fontsize=9.5,weight='bold')
 a.tick_params(labelsize=8)
for i,(color,label,v) in enumerate([('#b85321','50 °C',[33/107,3/277]),('#315675','Other temperatures',[22/410,24/1463])]):
 bars=ax.bar(np.arange(2)+.34*(i-.5),100*np.array(v),width=.32,color=color,label=label)
 ax.bar_label(bars,labels=[['33/107','3/277'],['22/410','24/1463']][i],fontsize=7,padding=2)
ax.set(ylim=(0,37),xticks=[0,1],xticklabels=['≤5 K','>5 K']);ax.set_ylabel('Reversals (%)',fontsize=8);ax.set_xlabel('Distance to nearer melting point',fontsize=8);ax.legend(fontsize=7,frameon=False)
for i,(k,l) in enumerate([('N#Cc1cccnc1','3-Pyridyl'),('N#Cc1ccncc1','4-Pyridyl'),('N#Cc1ccc([N+](=O)[O-])cc1','4-Nitrophenyl')]):
 v=n[n.old==k].sort_values('change')
 bx.scatter(v.change,i+np.linspace(-.16,.16,len(v)),c='#00786e',s=12)
bx.set_xscale('log');bx.set_yticks(range(3),['3-Pyridyl','4-Pyridyl','4-Nitrophenyl']);bx.invert_yaxis();bx.axvline(.05,c='0.5',ls='--',lw=.8);bx.set_xlabel('Nitrile − amide mole fraction (log scale)',fontsize=8)
for e in ['png','pdf']:fig.savefig(out/('FigureS2.'+e),dpi=500)
print('P184 outputs:',out)
