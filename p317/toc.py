"""Graphical abstract for the paired 303.15 K liquidus example, Abranches et al., DOI 10.1021/acs.jpcb.0c02386."""
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D as rd
import io
from PIL import Image
from pathlib import Path
P,G,O,K,M='#604076','#247355','#9B6515','#302B37','#696370'
mpl.rcParams.update({'font.family':['Times New Roman','Microsoft YaHei'],'font.weight':'bold','font.size':8,'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.labelweight':'bold','axes.labelcolor':K,'axes.edgecolor':K,'text.color':K,'xtick.color':K,'ytick.color':K,'axes.linewidth':.7,'xtick.major.size':2.6,'mathtext.fontset':'stix','pdf.fonttype':42,'axes.unicode_minus':False})
f=plt.figure(figsize=(3.25,1.75))
ax=f.add_axes([.295,.232,.671,.62])
ax.set_xlim(.10,.50)
ax.set_ylim(0,2)
ax.set_yticks([]);ax.set_xticks([.1,.2,.3,.4,.5]);ax.tick_params(pad=2,labelsize=7.3)
ax.set_xlabel('Mole fraction of 1-hexadecanol',size=8.1,labelpad=2.6)
ax.axvline(.4,linestyle=(0,(2,2)),color=O,lw=.85)
for smi,name,c,y,left,right in [('CC(C)c1ccc(C)cc1O','Thymol',P,1.54,.3672,.4267),('CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O','L-Menthol',G,.51,.1768,.2522)]:
 m=Chem.MolFromSmiles(smi)
 if name=='L-Menthol':assert Chem.FindMolChiralCenters(m)==[(3,'S'),(6,'R'),(9,'R')]
 d=rd.MolDraw2DCairo(760,390);opts=d.drawOptions();opts.bondLineWidth=8;opts.fixedFontSize=69;opts.useBWAtomPalette();opts.padding=.02
 d.DrawMolecule(m);d.FinishDrawing()
 f.add_axes([.019,.232+y*.31-.084,.237,.224]).imshow(Image.open(io.BytesIO(d.GetDrawingText())))
 f.axes[-1].axis('off')
 f.text(.137,.232+y*.31-.119,name,fontsize=7.9,color=c,ha='center',va='center')
 ax.hlines(y,.10,.50,color='#ccc6d1',lw=.75,zorder=-1)
 ax.hlines(y,left,right,color=c,lw=5.2,zorder=3)
 ax.vlines([left,right],y-.15,y+.15,color=c,lw=1,zorder=3)
 ax.text((left+right)*.5,y-.19,'%.3f–%.3f'%(left,right),fontsize=7.6,va='top',ha='center',color=c,bbox=dict(facecolor='white',pad=.4,edgecolor='none'))
f.text(.63,.927,'Liquid interval at 30 °C',fontsize=9.1,ha='center',va='center')
for ext in ('pdf','png'):f.savefig('TOC.'+ext,dpi=600)
f.savefig('TOC_preview.png',dpi=200)
