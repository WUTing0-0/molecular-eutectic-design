from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np,pandas as pd
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D
import io
from PIL import Image
K,B,V,O,G='#222536','#238BBF','#805ECB','#D55351','#008D98'
mpl.rcParams.update({'font.family':['Arial','Microsoft YaHei','DejaVu Sans'],'font.weight':'normal','axes.labelweight':'normal','font.size':11.5,'pdf.fonttype':42,'axes.spines.right':False,'axes.spines.top':False,'mathtext.fontset':'stixsans','legend.frameon':False,'legend.fontsize':10.5,'axes.linewidth':.88,'lines.linewidth':1.85,**{i:K for i in ['text.color','axes.labelcolor','axes.edgecolor','xtick.color','ytick.color']}})
m=pd.read_csv('bound.csv');r=pd.read_csv('threshold.csv')
s=pd.read_csv('case.csv') if Path('case.csv').exists() else None
al='CCCCCCCCCCCCCCCCO'
def save(j):
 fig.savefig(f'preview{j}{lang}.png',dpi=113,bbox_inches='tight',pad_inches=.065)
 fig.savefig(f'Fig{j}{lang}.png',dpi=440,bbox_inches='tight',pad_inches=.065)
 fig.savefig(f'Fig{j}{lang}.pdf',bbox_inches='tight',pad_inches=.065);plt.close(fig)
def letter(ax,i,x=-.17,y=1.04):ax.text(x,y,i,fontsize=15,transform=ax.transAxes)
def grid():
 fig,aa=plt.subplots(2,2,figsize=(8.6,6.12))
 fig.subplots_adjust(left=.13,right=.971,top=.91,bottom=.103,wspace=.47,hspace=.61)
 for j,ax in enumerate(aa.flat):
  ax.tick_params(labelsize=10.5,direction='out',length=3)
  ax.set_axisbelow(True)
  fig.text([.008,.508][j%2],[.944,.445][j//2],'ABCD'[j],fontsize=16,weight="bold")
 return (fig,*aa.flat)
def key(ax,n=2):
 ax.legend(loc='lower center',bbox_to_anchor=(.5,1.005),ncol=n,columnspacing=1,handletextpad=.4,handlelength=1.35,borderaxespad=0)
def linegrid(ax,x='x'):
 ax.grid(axis=x,color='#DBE4E8',lw=.64)
for lang in (['EN','CN'] if '--both' in __import__('sys').argv else ['EN']):
 m=pd.read_csv('bound.csv');r=pd.read_csv('threshold.csv')
 def t(e,c):return e if lang=='EN' else c
 def mark(x,y,l):fig.text(x,y,l,weight='bold',fontsize=16,va='top')
 if s is not None:
  fig=plt.figure(figsize=(8.7,5.9))
  u=fig.add_axes([.04,.758,.95,.222]);u.axis('off')
  v=fig.add_axes([.10,.315,.49,.37]);c=fig.add_axes([.703,.315,.27,.37])
  e=fig.add_axes([.041,.01,.942,.17])
  mark(.002,.99,'A');mark(.002,.745,'B');mark(.618,.745,'C');mark(.002,.19,'D')
  for j,(sm,l) in enumerate([(al,t('1-Hexadecanol','1-十六醇')),('Cc1ccc(C(C)C)c(O)c1',t('Thymol','百里香酚')),('CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O',t('L-Menthol','L-薄荷醇'))]):
   dr=rdMolDraw2D.MolDraw2DCairo(*[(1570,260),(740,590),(740,590)][j]);dr.drawOptions().maxFontSize=105;dr.drawOptions().bondLineWidth=9;dr.DrawMolecule(Chem.MolFromSmiles(sm));dr.FinishDrawing()
   b=u.inset_axes([[0,.3,.402,.57],[.46,.26,.193,.745],[.765,.26,.193,.745]][j]);b.imshow(Image.open(io.BytesIO(dr.GetDrawingText())));b.axis('off')
   u.text([.201,.555,.863][j],.053,'ABC'[j]+'   '+l,ha='center',color=[K,B,V][j],weight='bold')
  u.text(.43,.6,'+',ha='center',va='center',fontsize=22)
  u.text(.707,.6,t('or','或'),ha='center',va='center',fontsize=12)
  v.axvline(.398,ymax=.83,c='#9C9CA4',ls=':',lw=1.1)
  for j,g in s.groupby(s.A_SMILES==al):
   g=g.sort_values('x');v.plot(g.x,g.observed_K-273.15,'o-' if j else 's-',color=B if j else V,label='A + B' if j else 'A + C',ms=5)
  v.scatter([.398,.398],[28.65,35.95],s=84,facecolors='none',edgecolors=K,zorder=8,lw=1.1);v.axhline(30,color=K,ls='--',lw=1);v.set(xlabel=t('Mole fraction of A','A 的摩尔分数'),ylabel=t('Temperature (°C)','温度 (°C)'),ylim=(25,52));v.legend(loc='upper center',ncol=2,columnspacing=1,handlelength=1.4)
  v.set_xlabel(t('Mole fraction of A, $x_A$','A 的摩尔分数'))
  c.axhline(30,color=K,ls='--',lw=1.2)
  for j,g in enumerate([s[s.A_SMILES.eq(al)],s[s.B_SMILES.eq(al)]]):
   T=g.loc[np.isclose(g.x,.398),'observed_K'].item()-273.15;col=[B,V][j]
   c.plot([j,j],[30,T],lw=4,c=col);c.scatter(j,T,s=82,c=col,zorder=3)
   c.text(j,T+(.65 if j else -1.25),f'{T:.2f} °C',ha='center',color=col,fontsize=12)
  c.set(xticks=[0,1],xticklabels=['A + B','A + C'],xlabel=r'$x_A = 0.398$',ylabel='',ylim=(26,38.5),xlim=(-.56,1.56))
  c.text(-.26,30.42,'30 °C',ha='center');c.text(.51,33,'ΔT = 7.3 K',color=V,ha='center',weight='bold');c.annotate('',(.5,35.95),(.5,33.95),arrowprops=dict(arrowstyle='->',color=V));c.annotate('',(.5,28.65),(.5,32.95),arrowprops=dict(arrowstyle='->',color=V))
  e.axis('off')
  for j,(l,f,col) in enumerate([(t('Solid reference','固态参照'),r'$T_m,\ \Delta H_{fus}\ \to\ b_i$',B),(t('Ideal margin','理想余量'),r'$m_i=b_i-\ln x_i$',G),(t('Both solids','两种固相'),r'$m_i-\ln\gamma_i\geq 0$',V),(t('Library only','仅组合库'),'SLE + LLE',G)]):
   x=.005+j*.259
   e.add_patch(FancyBboxPatch((x,.10),.212,.75,boxstyle='round,pad=.004,rounding_size=.013',fc=col+'14',ec=col,lw=1,clip_on=False))
   e.text(x+.106,.65,l,va='center',color=K,ha='center',weight='bold',fontsize=10.6)
   e.text(x+.106,.32,f,ha='center',va='center',fontsize=12)
   if j:e.annotate('',(x-.005,.475),(x-.043,.475),arrowprops=dict(arrowstyle='->',color=K,lw=1.3,shrinkA=0,shrinkB=0))
  save(1)
 fig,u,v,ax3,ax4=grid()
 for j,c in enumerate([B,V]):
  l,h=[(.36723255813953576,.4266874999999992),(.1768103448275862,.2522297297297295)][j]
  y=1-j;u.plot([l,h],[y,y],color=c,lw=9,solid_capstyle='round');u.text((l+h)/2,y+.2,f'{l:.3f}–{h:.3f}',ha='center',color=c,bbox=dict(facecolor='white',edgecolor='none',pad=.6))
 u.scatter([.398],[1],s=55,color='white',edgecolor=K,zorder=7);u.scatter([.398],[0],marker='x',color=O,zorder=7,s=46,lw=2);u.axvline(.398,color=K,ls='--',lw=1.3,zorder=0);u.text(.39,-.37,'0.398',ha='right');u.set(xlim=(.1,.51),ylim=(-.5,1.5),yticks=[0,1],yticklabels=['A+C','A+B'],xlabel=t('Mole fraction of A at 30 °C','30 ℃ 时 A 的摩尔分数'))
 g=m[m.width>0];xx=np.linspace(0,g.width.max()*1.04);v.fill_between(xx,-xx/2,xx/2,color=G+'19');v.plot(xx,xx/2,'--',c=G,lw=1);v.plot(xx,-xx/2,'--',c=G,lw=1)
 for sel,c,l in [(~g.loss,G,t('Retained','保留')),(g.loss,O,t('Loss','损失'))]:
  v.scatter(g.width[sel],g.drift[sel],color=c,s=42,edgecolors='white',lw=.5,label=l+'  '+str(sum(sel)))
 v.set(xlabel=t('Width gain, ΔW','宽度增加量 ΔW'),ylabel=t('Midpoint shift, ΔM','中点位移 ΔM'));v.legend(loc='lower center',ncol=2,bbox_to_anchor=(.5,.98),columnspacing=.5,handletextpad=.1)
 k=g.assign(left=g.width/2-g.drift,right=g.width/2+g.drift).sort_values('right')
 assert (k.right<0).sum()==19 and (k.left<0).sum()==2
 pass
 y=np.arange(1,64)
 ax3.axhline(0,c=K,lw=1)
 for h,col,lab,mk in [('left',G,t('A-poor','贫 A 端'),'o'),('right',O,t('A-rich','富 A 端'),'s')]:
  ax3.scatter(y,k[h],c=col,marker=mk,s=23,label=lab,lw=0)
 ax3.set(xlabel=t('Comparisons by A-rich extension','按富 A 端扩展量排序'),ylabel=t('Outward displacement','边界向外位移'),xlim=(-1,65),xticks=[1,19,40,63]);key(ax3)
 ax3.fill_between([0,19.5],-.247,0,color=O+'12')
 ax4.axvline(0,color=K,lw=1)
 a2=pd.read_csv('loss.csv').iloc[4:7];assert a2.loss.eq(21).all()
 for j,col,h,l in [(-1,B,'hit',t('Detected','检出')),(1,O,'extra',t('False alarm','误报'))]:
  ax4.barh([2,1,0],j*a2[h],color=col,height=.48,label=l)
  for i,n in enumerate(a2[h]):ax4.text((n+1.2)*j,2-i,str(n),color=col,ha='center',va='center')
 ax4.set(yticks=[2,1,0],yticklabels=['U2','SAC','HANNA'],xlim=(-12,22),xticks=[-10,-5,0,5,10,15,20],xticklabels=[10,5,0,5,10,15,20],xlabel=t('Predicted losses (states)','预测失效状态数'),ylim=(-.55,2.55));key(ax4)
 save(2)
 fig=plt.figure(figsize=(8.9,6.35))
 mark(.001,.997,'A');mark(.001,.475,'B');mark(.375,.475,'C');mark(.695,.475,'D')
 main=fig.add_axes([.155,.605,.80,.293])
 u=fig.add_axes([.085,.103,.255,.294]);v=fig.add_axes([.424,.103,.216,.294]);ax4=fig.add_axes([.79,.103,.18,.294])
 ep=pd.read_csv('endpoints.csv').merge(r[['id','temp','S','q','r']],on=['id','temp'])
 assert len(ep)==114 and np.allclose(ep.r_model,np.log((1-ep.u11)/(1-ep.u00)))
 ep['qm']=ep.r_model-ep.S
 sub=r[r['rank']&(r.agree==0)].sort_values('q')
 qmat=sub[['id','temp','q']].merge(ep.pivot(index=['id','temp'],columns='model',values='qm').reset_index(),on=['id','temp'])
 assert len(qmat)==8 and (qmat[['U2','SAC','HANNA']].mul(qmat.q,axis=0)<0).all().all()
 qmat.to_csv('contrasts.csv',index=False)
 case=ep[(ep.id==1095)&(ep.temp==50)].set_index('model')
 S=case.S.iloc[0];R=case.r.iloc[0]
 main.set(xlim=(-.035,.276),ylim=(-.55,3.65),xticks=[0,.05,.10,.15,.20,.25],yticks=[3,2,1,0],yticklabels=[t('Interpolated','实测插值'), 'U2','COSMO-SAC','HANNA'],xlabel=t('Log ratio of saturation mole fractions, r','饱和摩尔分数对数比 r'))
 main.tick_params(axis='y',length=0,pad=7);main.spines['left'].set_visible(False)
 main.axvspan(0,S,fc='#E3F6FB');main.axvspan(S,.276,fc='#EEE9FC')
 for xx,tx in [(0,t('Equal saturation fractions','饱和组成相同')+'   r = 0'),(S,t('Zero liquid contrast','液相差为零')+'   r = S = 0.195')]:
  main.axvline(xx,c=K,lw=1.1,ls='--');main.text(xx,3.99,tx,ha='center',weight='bold',fontsize=11)
 for y1,xx in zip([3,2,1,0],[R,*case.loc[['U2','SAC','HANNA'],'r_model']]):
  col=G if y1==3 else V
  main.annotate('',(xx,y1),(S,y1),arrowprops=dict(arrowstyle='-|>',mutation_scale=12,color=col,lw=2.2,shrinkA=0,shrinkB=0))
  main.text(xx+(.005 if xx>S else -.005),y1,f'{xx:.3f}',ha='left' if xx>S else 'right',va='center',color=col,weight='bold')
 main.text(.107,1.35,'q = r − S',ha='center',fontsize=15)
 main.text(.107,.48,t('Partial cancellation','部分抵消')+'   q < 0',color=G,ha='center',weight='bold',fontsize=10.3)
 main.text(.236,3,t('Reinforcement','协同')+'   q > 0',color=V,ha='center',weight='bold',fontsize=10.3)
 fig.text(.52,.965,t('1,8-Octanediamine with naphthalene (B) or biphenyl (C)     ·     50 °C','固定 1,8-辛二胺     萘 (B)  →  联苯 (C)     ·     50 ℃'),ha='center',weight='bold',fontsize=12)
 x=np.array([-.75,.75]);u.fill_between(x, x, .76,color=V+'0C');u.plot(x,x,'--',c=V,lw=1.35);u.axhline(0,color=K,lw=1.1)
 for k,c in [(1,B),(0,O)]:
  z=r[(r['rank']&(r.agree==0))==(k==0)];u.scatter(z.S,z.r,zorder=5 if k==0 else 2,s=53 if k==0 else 31,color=c,edgecolor='white',lw=.5)
 u.set(xlabel=t('Solid contrast, S','固态差 S'),ylabel=t('Interpolated r','插值所得 r'),xlim=(-.76,.76),ylim=(-.73,.73));u.text(-.69,.54,'q > 0',color=V);u.text(.38,-.59,'q < 0',color=V);u.text(-.68,.046,'r = 0',color=K,fontsize=9);u.text(.27,.54,'r = S',color=V,fontsize=9,rotation=30)
 from matplotlib.colors import LinearSegmentedColormap
 mat=qmat[['q','U2','SAC','HANNA']].values
 v.imshow(mat,cmap=LinearSegmentedColormap.from_list('sign',[G,'#FFFFFF',V]),vmin=-.26,vmax=.26,aspect='auto')
 for i,j in np.ndindex(mat.shape):
  v.text(j,i,'+' if mat[i,j]>0 else '−',ha='center',va='center',color=K if abs(mat[i,j])<.175 else 'white',weight='bold',fontsize=12)
 v.axvline(.5,color=K,lw=1)
 v.set(xticks=range(4),xticklabels=[t('Inferred','推断'),'U2','SAC','HANNA'],yticks=range(8),yticklabels=['1','2*','3','4','5','6','7','8'])
 v.tick_params(length=0,axis='both',labelsize=9.0);v.set_xlabel(t('Sign of q at nominal S','标称 S 下 q 的符号'))
 v=ax4
 y=np.arange(4);cats=[t('Both','两者'),t('Order only','仅排序'),t('q only','仅 q'),t('Neither','均未定')]
 z=r.dropna(subset=['rmin']);ret=z.rmin*z.rmax>0;liq=(z.rmin-z.S)*(z.rmax-z.S)>0;counts=[(ret&liq).sum(),(ret&~liq).sum(),(~ret&liq).sum(),(~ret&~liq).sum()];assert counts==[18,10,4,1]
 ct=r[r['rank']].agree.value_counts().sort_index();assert ct.tolist()==[8,6,10,7]
 v.barh(y,counts,color=[G,B,V,'#9BAABC'],height=.55);v.set(yticks=y,yticklabels=cats,xlabel=t('Cases at ±1 K','±1 K 下的比较数'),xlim=(0,22));v.invert_yaxis();v.bar_label(v.containers[0],padding=4)
 save(3)
 fig=plt.figure(figsize=(9.25,6.25))
 mark(.001,.998,'A');mark(.495,.998,'B')
 mark(.001,.47,'C');mark(.389,.47,'D')
 a=fig.add_axes([.088,.602,.382,.324]);b=fig.add_axes([.616,.602,.356,.324])
 v=fig.add_axes([.082,.104,.253,.287]);ax3=fig.add_axes([.512,.104,.454,.287])
 z=pd.read_csv('ranking.csv')
 temp=np.linspace(20,65,901)
 caps={'T_C':temp}
 for tm,H,l,co,ls in [(324.2,22010,t('Thymol','百里香酚'),B,'-'),(316.7,12830,t('L-Menthol','L-薄荷醇'),V,'--')]:
  if s is not None:assert ((s.A_tm.eq(tm)&s.A_H.eq(H))|(s.B_tm.eq(tm)&s.B_H.eq(H))).any()
  vals=np.minimum(1,np.exp(-H/8.314462618*(1/(temp+273.15)-1/tm)))
  caps[str(tm)]=vals
  a.plot(temp,vals,ls,c=co,label=l,lw=2.3)
  a.vlines(tm-273.15,.38,1,color=co,lw=.85,ls=':')
  a.scatter(tm-273.15,1,color=co,s=38,zorder=5)
 pd.DataFrame(caps).to_csv('ideal_caps.csv',index=False)
 a.axvspan(51.05,65,color='#E5F6FB',zorder=-5)
 a.text(58,.74,t('Both = 1','均为 1'),ha='center',color=B,weight='bold')
 a.set(xlim=(20,65),ylim=(.38,1.06),xticks=[20,30,40,50,60],xlabel=t('Temperature (°C)','温度 (°C)'),ylabel=t('Ideal mole fraction limit','理想摩尔分数上限'));key(a)
 cols=[G,'#D8DEEC',O];leg=t(['Correct','Tie','Wrong'],['正确','平局','错误'])
 for j,reg in enumerate(['below','between','above']):
  for k,n in enumerate(['理想','全量']):
   row=z[(z.scope=='全部'+reg)&(z.policy==n)].iloc[0];y=6-2.5*j-k
   base=0
   for h,col,lab in zip(['correct','tie','wrong'],cols,leg):
    num=row[h]/row.clear*100
    b.barh(y,num,left=base,height=.77,color=col,label=lab if j+k==0 else None);base+=num
   assert abs(base-100)<.001
   b.text(102,y,f'{100*row.score:.1f}',va='center',ha='left',fontsize=10.2,weight='bold' if j==2 else 'normal')
  b.text(-22,5.5-2.5*j,t(['Below','Between','≥ both'],['低于','之间','≥两者'])[j],ha='right',va='center',fontsize=10.1)
 b.set(xlim=(0,119),ylim=(-.6,6.6),yticks=[6,5,3.5,2.5,1,0],yticklabels=t(['Ideal','Full'],['理想','全量'])*3,xticks=[0,25,50,75,100],xlabel=t('Share of rankings (%)','排序结果占比 (%)'))
 b.spines['bottom'].set_bounds(0,100);b.tick_params(axis='y',length=0,labelsize=9.8)
 b.legend(loc='lower center',bbox_to_anchor=(.415,1.005),ncol=3,handlelength=1,columnspacing=.7,handletextpad=.3,borderaxespad=0,fontsize=10)
 b.text(108,7,t('Score','得分'),ha='center',fontsize=9.6)
 for j,(sc,co,l,mk) in enumerate([('全库',B,t('All','全部'),'o'),('全库·三新',G,t('Unseen','未见组'),'s')]):
  zz=z[z.scope==sc].set_index('policy').loc[['理想','分级','自适应','全量']]
  v.plot(100*zz.rate,100*zz.score,c=co,marker=mk,ms=6,label=l,lw=1.3,linestyle='--' if j else '-')
  for idx,row in zz.iterrows():
   if idx=='分级':
    v.annotate(t('Tier','分级'),(100*row.rate,100*row.score),xytext=(0,7),textcoords='offset points',ha='center',fontsize=9.8,color=co)
 v.set(xlim=(-6,106),ylim=(88,98.6),xticks=[0,50,100],xlabel=t('Evaluated (%)','计算比例 (%)'),ylabel=t('Ranking score (%)','排序得分 (%)'));key(v);linegrid(v,'y')
 g=pd.read_csv('matchedOld.csv').iloc[[0,1,3,2]];y=np.arange(4)
 labs=[t('Priority','优先序'),'U2','HANNA','SAC']

 for j,(_,row) in enumerate(g.iterrows()):
  co=G if row.lo>0 else V
  ax3.axhline(j,color="#e7edf1",lw=.7,zorder=-3)
  ax3.plot(np.array([row.lo,row.hi])*100,[j,j],color=co,lw=2)
  ax3.plot(row.gain*100,j,'o',color=co,ms=7)
  ax3.text(5.67,j,f'{row.gain*100:+.2f}',ha='right',va='center',color=co,weight='bold')
 ax3.axvline(0,c=K,lw=1,ls='--')
 ax3.set(yticks=y,yticklabels=labs,xticks=[-1,0,1,2,3,4,5],xlim=(-1.5,5.85),ylim=(3.54,-.54),xlabel=t('Gain at low minus high fraction (pp)','低含量增益 − 高含量增益（百分点）'))
 ax3.text(-1.42,-.84,t('High fraction favored','高含量获益更多'),ha='left',fontsize=10)
 ax3.text(5.68,-.84,t('Low fraction favored','低含量获益更多'),ha='right',fontsize=10)
 for ax in [a,b,v,ax3]:ax.tick_params(labelsize=10)
 save(4)
 fig=plt.figure(figsize=(9.35,7.05))
 for x,y,l in [(.001,.995,'A'),(.47,.995,'B'),(.001,.576,'C'),(.582,.576,'D'),(.582,.29,'E')]:mark(x,y,l)
 a=fig.add_axes([.112,.705,.307,.216]);b=fig.add_axes([.577,.705,.398,.216])
 c=fig.add_axes([.136,.106,.392,.408]);d=fig.add_axes([.69,.381,.285,.15]);e=fig.add_axes([.69,.106,.285,.15])
 h=pd.read_csv('difficult.csv').query("scope=='common'")
 y=np.array([2,1,0]);base=np.zeros(3);labs=['U2','SAC','HANNA']
 for col,co,lab in zip([['pass'],['short'],['wrong','zero','other']],[G,V,O],t(['Pass','Too weak','Other'],['通过','降低不足','其余'])):
  x=h[col].sum(axis=1).values
  a.barh(y,x,left=base,height=.65,color=co,label=lab)
  for j,num in enumerate(x):a.text(base[j]+num/2,y[j],str(num),ha='center',va='center',color='white',weight='bold',fontsize=10)
  base+=x
 a.set(yticks=y,yticklabels=labs,xticks=[0,200,400,667],xlim=(0,667),xlabel=t('Ideal misses (states)','理想法漏判的状态数'));key(a,3)

 cols=[B,V,G]
 for j,(m,cc,lab,mark0) in enumerate(zip('ush',cols,labs,['o','s','^'])):
  f=pd.read_csv('bins.csv').query("set=='core' and model==@m")
  xx=np.arange(5)+(j-1)*.095
  b.scatter(xx,f.accuracy*100,s=40,marker=mark0,c=cc,label=lab,zorder=4)
  b.plot(xx,f.accuracy*100,c=cc,lw=1.1,alpha=.8)
 b.set(xlim=(-.32,4.35),ylim=(40,104),yticks=[40,60,80,100],xticks=np.arange(5),xticklabels=['≤2','2–5','5–10','10–20','>20'],xlabel=t('Distance from measured liquidus (K)','距实测液相线的温差 (K)'),ylabel=t('Correct (%)','正确率 (%)'));key(b,3);linegrid(b,'y')
 c.axvline(0,color=K,ls='--',lw=1)
 r=pd.read_csv('control.csv')
 for j,(sub,co,l,mk) in enumerate([('pooled',B,t('Model','模型'),'o'),('study-side',V,t('Model × study × side','模型 × 文献 × 边界侧'),'s')]):
  for y,(_,row) in enumerate(r[r.control==sub].iterrows()):
   yy=3-y+.15-j*.3
   c.plot([row.lo*100,row.hi*100],[yy,yy],color=co,lw=1.8)
   c.plot(100*row.effect,yy,mk,ms=6,color=co,label=l if y==0 else None)
 c.set(xlim=(-5.5,11.4),xticks=[-4,0,4,8],ylim=(-.55,3.55),yticks=[3,2,1,0],yticklabels=t(['Project','External','XRD','Broad'],['项目内','严格外部','衍射组','宽口径']),xlabel=t('Adjusted difference (pp)','调整后正确率差（百分点）'))
 c.tick_params(axis='y',labelsize=10);key(c)
 z=pd.read_csv('summary.csv').query("scope=='all'").set_index('rule')
 for k,co,l,dx,dy in [('priority',B,t('Priority','优先序'),-12,-15),('any',O,t('Any','任一'),-21,6),('all',V,t('All','一致'),4,-1),('mean',G,t('Mean','平均'),5,3)]:
  pt=z.loc[k];d.scatter(pt.fp,pt.fn,color=co,s=45);d.annotate(l,(pt.fp,pt.fn),xytext=(dx,dy),textcoords='offset points',color=co,fontsize=10)
 d.set(xlim=(0,790),ylim=(760,1180),xticks=[0,300,600],yticks=[800,950,1100],xlabel=t('False passes','误放数'),ylabel=t('Misses','漏判数'))

 data=pd.read_csv('transfer393.csv').query("method=='batch' and score=='w'").set_index('scope').loc[['all','novel','extra']]
 for y,(_,row) in enumerate(data.iterrows()):
  yy=2-y
  e.plot([100*row.lo,100*row.hi],[yy,yy],lw=2,c=G)
  e.plot(100*row.recall,yy,'o',ms=6,c=G)
  e.text(102,yy,f'{100*row.recall:.1f}',ha='right',va='center',fontsize=10,weight='bold')
 e.axvline(20,color=K,lw=1,ls='--')
 e.set(yticks=[2,1,0],yticklabels=t(['All','Unseen','Restricted'],['全部','未见分子','加严组']),xlim=(0,105),ylim=(-.6,2.6),xticks=[0,20,40,60,80],xlabel=t('Ideal errors flagged (%)','理想错误捕获率 (%)'))
 for ax in [a,b,d,e]:ax.tick_params(labelsize=10)
 save(5)
