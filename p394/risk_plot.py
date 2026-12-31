import os
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
from matplotlib import pyplot as plt
import pandas as p,numpy as n
plt.rcParams.update({'font.family':['Arial','Microsoft YaHei','DejaVu Sans'],'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'axes.labelcolor':'#222536','pdf.fonttype':42})
d=p.read_csv('bands.csv');q=p.read_csv('transfer393.csv');s=p.read_csv('risk.csv')
for lang in (['CN','EN'] if '--both' in __import__('sys').argv else ['EN']):
 def t(e,c):return c if lang=='CN' else e
 fig,axes=plt.subplots(2,2,figsize=(8.8,6.1))
 fig.subplots_adjust(left=.10,right=.98,wspace=.34,hspace=.55,top=.86,bottom=.11)
 a,b,c,h=axes.flat
 for j,(key,col,mark,label) in enumerate(zip(['all','novel','extra'],['#238BBF','#008D98','#805ECB'],'os^',t(['All','Unseen molecules','Additional source exclusion'],['全部','未见分子','进一步排除主相图来源']))):
  z=d[d.scope==key]
  a.plot(range(5),100*z.rate,marker=mark,color=col,label=label,lw=1.9)
  r=q.query("scope==@key and method=='batch'").set_index('score').loc[['D2','w']]
  b.errorbar(n.arange(2)+(j-1)*.18,100*r.recall,yerr=100*n.vstack([r.recall-r.lo,r.hi-r.recall]),color=col,marker=mark,ls='none',capsize=4)
  u=s.query("scope==@key and rule=='w'").iloc[0]
  c.plot([0,1],100*n.array([u.passErr,u['miss']]),marker=mark,color=col,lw=1.9)
  f=q.query("scope==@key and method=='fixed' and score=='D2'").iloc[0]
  h.plot([20,100*f.share],[100*r.recall.iloc[0],100*f.recall],color=col,marker=mark,lw=1.9)
 for ax,L in zip(axes.flat,'ABCD'):
  ax.text(-.22,1.05,L,transform=ax.transAxes,fontsize=15,weight='bold')
  ax.grid(axis='y',color='#DBE4E8',lw=.6);ax.set_axisbelow(True)
  ax.set_ylabel(t('Error capture (%)','错误捕获率 (%)'))
  ax.set_ylim(0,100)
 a.set_ylim(0,50);a.set_ylabel(t('Ideal error rate (%)','理想法错误率 (%)'))
 a.set_xticks(range(5),['≤0.5','0.5–1','1–2','2–4','>4']);a.set_xlabel(t('Scaled ideal distance D₂','组成加权距离 D₂'))
 b.set_xticks([0,1],['D₂',t('Pass priority','优先复核通过项')]);b.set_xlim(-.5,1.5)
 c.set_xticks([0,1],t(['False pass','False rejection'],['错误放行','错误拒绝']));c.set_xlim(-.35,1.35)
 h.set_xlabel(t('States flagged (%)','标记状态占比 (%)'));h.set_xlim(15,60);h.set_xticks([20,30,40,50,60])
 b.axhline(20,color='#6f7480',ls='--',lw=1)
 h.plot([15,60],[15,60],color='#6f7480',ls='--',lw=1)
 fig.legend(*a.get_legend_handles_labels(),ncol=3,loc='upper center',bbox_to_anchor=(.53,.998))
 for ext,dpi in [('png',420),('pdf',180),('jpg',99)]:fig.savefig('FigS5'+lang+'.'+ext,dpi=dpi,bbox_inches='tight',pad_inches=.05)
 plt.close()
