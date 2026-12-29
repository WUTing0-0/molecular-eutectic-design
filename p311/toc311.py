"""Graphical abstract from the same two experimental regimes as Figure 5E."""
from pathlib import Path
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
import numpy as np
p=Path(__file__).resolve().with_name('Data_S48.csv')
a=pd.read_csv(p).query("rule=='lower'").set_index('zone').loc[['between','above']]
assert a.n.tolist()==[3356,3458]
assert a.loss.round(5).tolist()==[0.00282,0.00988]
assert a.U2.round(5).tolist()==[0.00239,0.00261]
avail={v.name for v in fm.fontManager.ttflist}
for cn in [0,1]:
 families=[t for t in ('Times New Roman','SimSun','Noto Serif CJK SC','DejaVu Serif') if t in avail]
 mpl.rcParams.update({'font.family':families,'font.size':8,'font.weight':'bold','axes.labelweight':'bold','axes.spines.top':False,'axes.spines.right':False,'mathtext.fontset':'stix','pdf.fonttype':42})
 fig,ax=plt.subplots(figsize=(3.24,1.74))
 fig.subplots_adjust(left=.29 if cn else .31,right=.965,top=.763,bottom=.262)
 for i,k in enumerate(['loss','U2']):
  b=ax.barh(np.array([1,0])+.145*(1-2*i),a[k]*1000,height=.248,color=['#A7411C','#146381'][i],label=[['Lower melting point','UNIFAC 2.0'],['按较低熔点选择','UNIFAC 2.0']][cn][i])
  ax.bar_label(b,labels=['%.2f'%v for v in a[k]*1000],padding=2,fontsize=7.6)
 ax.set_yticks([1,0],[['Between\nmelting points','At or above\nboth'],['两熔点之间','达到或超过\n两个熔点']][cn],fontsize=7.6)
 ax.set_xticks([0,5,10]);ax.set_xlim(0,12.4)
 ax.set_xlabel(['Mean width lost','平均窗口宽度损失'][cn]+' (×10⁻³)',labelpad=1.1)
 ax.tick_params(length=2,pad=2)
 fig.legend(loc='upper center',ncol=2,frameon=False,handlelength=1,handletextpad=.4,columnspacing=1.4,bbox_to_anchor=(.5,1.01))
 out='TOC_'+['EN','CN'][cn]
 fig.savefig(out+'.png',dpi=600);fig.savefig(out+'.pdf');fig.savefig(out+'_preview.png',dpi=155);plt.close(fig)
