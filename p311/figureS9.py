"""Draw Figure S9 in English and Chinese from the derived contrasts produced by strength.py."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.ticker import MultipleLocator
folder=Path(__file__).resolve().parent
avail={v.name for v in fm.fontManager.ttflist}
families=[t for t in ('Times New Roman','SimSun','Noto Serif CJK SC','DejaVu Serif') if t in avail]
mpl.rcParams.update({'font.family':families,'font.size':12,'font.weight':'bold','axes.labelweight':'bold','axes.labelcolor':'#14293B','axes.linewidth':1.0,'mathtext.fontset':'stix','xtick.major.width':1.0,'ytick.major.width':1.0,'pdf.fonttype':42,'ps.fonttype':42})
m=pd.read_csv(folder/'S9A.csv')
g=pd.read_csv(folder/'S9B.csv')
s=m.S.iloc[0];lo=m.lo.iloc[0];hi=m.hi.iloc[0]
assert m.sol.str[:14].tolist()=='RYHBNJHYFVUHQT LRHPLDYGYMQRHN ZXEKIIBDNHEJCQ BDERNNFJNOPAEC KFZMGEQAYNKOFK LFQSCWFLJHTTHZ XEKOWRVHYACXOJ OKKJLVBELUTLKV ZMXDDKWLCZADIW WEVYAHXRMPXWCK LYCAIKOWRPUZTN'.split()
e=np.log(1.1/.9)
navy='#172F46';gray='#657789';teal='#007D73';red='#BB4927';blue='#236896'
for cn in [False,True]:
 def tr(en,zh):return zh if cn else en
 names=tr('1,4-Dioxane|1-Butanol|Isobutanol|1-Propanol|2-Propanol|Ethanol|Ethyl acetate|Methanol|DMF|Acetonitrile|Ethylene glycol','1,4-二氧六环|正丁醇|异丁醇|正丙醇|异丙醇|乙醇|乙酸乙酯|甲醇|DMF|乙腈|乙二醇').split('|')
 fig=plt.figure(figsize=(10.0,4.45))
 a=fig.add_axes([.162,.161,.338,.744]);b=fig.add_axes([.60,.161,.38,.744])
 for ax in [a,b]:
  ax.spines[['right','top']].set_visible(False)
  ax.tick_params(colors=navy,labelsize=12)
  ax.spines[['bottom','left']].set_color(navy)
 for pos,l in zip([.012,.53],'AB'):fig.text(pos,.93,l,fontsize=17,color=navy)
 a.set_xlim(-4.12,.18);a.set_ylim(-.6,10.6)
 a.set_yticks(range(11),names[::-1]);a.tick_params(axis='y',length=0,pad=6,labelsize=11.5)
 a.set_xticks([-4,-3,-2,-1,0])
 a.axvspan(lo,hi,color='#E6EDF2',lw=0)
 a.axvline(s,color=blue,ls='--',lw=1.25)
 a.axvline(0,color=navy,lw=1)
 a.text(s,10.85,r'$S$',ha='center',va='bottom',fontsize=15,color=blue)
 for j,v in enumerate(m.r):
  color=red if v+e<lo else (teal if v-e>hi else gray)
  a.errorbar(v,10-j,xerr=e,marker='o',color=color,ms=6.6 if color!=gray else 5.6,elinewidth=1.55,capsize=3,markeredgewidth=1.2,zorder=4)
 a.set_xlabel(tr(r'Log solubility ratio, $r_s$','溶解度对数比'),labelpad=6,fontsize=13)
 b.set_xlim(-2.5,172);b.set_ylim(-2.95,2.02)
 b.axhspan(-e,e,color='#E6EDF2',lw=0); b.axhline(0,c=gray,lw=1.0,ls='--')
 b.axhline(-e,c='#BECBD4',lw=.6); b.axhline(e,c='#BECBD4',lw=.6)
 b.set_xticks([1,40,80,120,169]);b.set_yticks([-2,-1,0,1,2])
 for cat,col,lbl,xy in [('reversed',blue,tr('Reversed','反转'),(43,-2.52)),('unresolved',gray,tr('Unresolved','未定'),(63,.61)),('preserved',teal,tr('Preserved','不变'),(133,-.65))]:
  use=g.category==cat
  b.scatter(np.arange(1,len(g)+1)[use],g.loc[use,'oriented_min'],s=14,color=col,linewidths=0,zorder=3)
  b.text(*xy,lbl+'  '+str(sum(use)),ha='center',va='center',color=col,fontsize=11.8)
 b.set_xlabel(tr('Comparison, ordered by minimum','按最小值排列的比较序号'),labelpad=6,fontsize=13)
 b.set_ylabel(tr('Minimum oriented log ratio','定向对数比的最小值'),labelpad=4,fontsize=12.8)
 out='FigureS9_'+('CN' if cn else 'EN')
 for ext in ['pdf','png']:fig.savefig(out+'.'+ext,dpi=420)
 fig.savefig(out+'_preview.png',dpi=88)
 plt.close(fig)
