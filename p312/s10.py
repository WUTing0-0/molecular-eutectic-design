"""Plot manuscript Figure S10. From the repo root run python p312/s10.py."""
from pathlib import Path
import pandas as pd,numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
root=Path(__file__).resolve().parent
z=pd.read_csv(root/'cases12.csv')
u=pd.read_csv(root/'paired_controls.csv').query("cohort=='exclude39' and alcohol=='ethanol'")
assert len(u)==121 and (u.from_alcohol>0).sum()==95 and (u.from_ester>0).sum()==62
ink='#132d44';red='#bc4a26';blue='#126489';green='#00786e';gray='#708395'
avail={v.name for v in fm.fontManager.ttflist}
font=[x for x in ('Times New Roman','SimSun','Noto Serif CJK SC','DejaVu Serif') if x in avail]
mpl.rcParams.update({'font.family':font,'font.size':12.4,'font.weight':'bold','axes.labelweight':'bold','axes.labelcolor':ink,'axes.edgecolor':ink,'text.color':ink,'xtick.color':ink,'ytick.color':ink,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
for cn in [False,True]:
 def tr(a,b):return b if cn else a
 fig=plt.figure(figsize=(10,4.3))
 a=fig.add_axes([.089,.169,.348,.681])
 b=fig.add_axes([.575,.169,.408,.681])
 fig.text(.008,.92,'A',size=18);fig.text(.48,.92,'B',size=18)
 y=np.arange(1,13)
 a.axvline(-1,color=gray,ls='--',lw=1.2)
 a.axvline(0,color=ink,lw=.9)
 a.hlines(y,z.q_offset/z.absS,z.q_reinforce/z.absS,color='#b5c2cd',lw=1.55)
 a.scatter(z.q_offset/z.absS,y,marker='o',s=40,color=green,zorder=5,label=tr('Offset','抵消'))
 a.scatter(z.q_reinforce/z.absS,y,marker='D',s=32,color=red,zorder=5,label=tr('Reinforcement','协同'))
 a.set_yticks(y);a.set_ylim(12.6,.4);a.set_xlim(-1.15,2.5);a.set_xticks([-1,0,1,2])
 a.set_ylabel(tr('Solute pair','溶质对编号'))
 a.set_xlabel(tr('Liquid term / solid term','液相项 / 固相项'))
 a.legend(loc='lower center',bbox_to_anchor=(.51,1.016),ncol=2,frameon=False,columnspacing=1.2,handletextpad=.22,handlelength=1.3,borderaxespad=0)
 b.axvline(0,color=gray,ls='--',lw=1.1)
 for j,(col,lab,color) in enumerate([('from_alcohol',tr('Ethanol','乙醇'),blue),('from_ester',tr('Methyl acetate','乙酸甲酯'),red)]):
  data=np.sort(u[col].values)
  x=np.arange(1,122)/121*100
  b.step(data,x,where='post',lw=2.05,color=color,label=lab,ls=['-','--'][j])
  b.scatter([np.median(data)],[61/121*100],edgecolor='white',s=54,color=color,zorder=10)
 b.legend(loc='lower center',bbox_to_anchor=(.51,1.016),ncol=2,frameon=False,columnspacing=1.1,handletextpad=.45,handlelength=1.9,borderaxespad=0)
 b.set_yticks([0,25,50,75,100]);b.set_ylim(-1,102)
 b.set_ylabel(tr('Cumulative fraction (%)','累计占比 (%)'))
 b.set_xlabel(tr('Log-ratio change on transfer to ethyl acetate','换为乙酸乙酯后的对数比变化'))
 for ax in [a,b]:
  ax.tick_params(direction='out',length=3.5,pad=3)
 name='FigureS10_'+('CN' if cn else 'EN')
 fig.savefig(name+'.pdf');fig.savefig(name+'.png',dpi=416);fig.savefig(name+'_small.png',dpi=85);plt.close()
