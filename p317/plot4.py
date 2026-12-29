import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
from PIL import Image
from pathlib import Path
import io
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D as rd
B,R,G,K,M,P='#604076','#247355','#9b6515','#302b37','#696370','#f7f0de'
mpl.rcParams.update({'font.family':['Times New Roman','Microsoft YaHei'],'font.weight':'bold','font.size':10,'axes.spines.right':False,'axes.spines.top':False,'axes.labelweight':'bold','axes.labelcolor':K,'axes.edgecolor':K,'text.color':K,'xtick.color':K,'ytick.color':K,'axes.linewidth':.85,'xtick.major.size':3,'ytick.major.size':3,'mathtext.fontset':'stix','pdf.fonttype':42,'axes.unicode_minus':False})
def read(n):return pd.read_csv((Path(__file__).resolve().parents[1] if n=='Fig4C' else Path(__file__).resolve().parent)/(n+'.csv'))
def tr(e,z):return z if lang=='CN' else e
def panel(i,e,z):
 j=i%2;y=1-(i//2)*.5
 f.text(.01+j*.5,y-.003,'AABC'[i],size=14);f.text(.054+j*.5,y-.003,'',size=11)
 return f.add_axes([.098+j*.5,y-.407,.384,.39])
def diag(a):
 a.plot([0,1],[0,1],transform=a.transAxes,ls='--',lw=1,color=M,zorder=0)
def lab(a,x,y,s,c=K):a.text(x,y,s,ha='center',va='center',color=c)
def line(a,x,y,c,m):a.plot(x,y,color=c,marker=m,ms=5.7,lw=1.55,mec='white',mew=.6)
def save(n):
 s='Figure%d_'%n+lang
 f.savefig(s+'.pdf');f.savefig(s+'.png',dpi=450);plt.close(f)
 im=Image.open(s+'.png');im.thumbnail((790,850));im.save(s+'_view.png')
for lang in ('EN','CN'):
 def molecule(a,sm,rect,expected=None):
  mol=Chem.MolFromSmiles(sm)
  if expected:assert Chem.MolToInchiKey(mol)==expected
  d=rd.MolDraw2DCairo(800,500);o=d.drawOptions();o.bondLineWidth=11;o.fixedFontSize=55;o.useBWAtomPalette();o.padding=.04
  d.DrawMolecule(mol);d.FinishDrawing()
  inset=a.inset_axes(rect);im=Image.open(io.BytesIO(d.GetDrawingText())).convert("RGBA");im.putalpha(Image.fromarray(255-np.asarray(im)[:,:,0]));inset.imshow(im);inset.axis('off')
 f=plt.figure(figsize=(7.3,6.4))
 def txt(x,y,s,c=K,sz=10,al='center'):f.text(x,y,s,color=c,size=sz,ha=al,va='center')
 txt(.01,.964,'A',K,14,'left')
 q=read('F4_weights').set_index('family').loc[['acid','N-methylation','nitrile','phenol','ketone']]
 print(q.n.sum())
 sm=[('CCCCCCCCCCCC(=O)O','CCCCCCCCCCCC(=O)OC'),('CCCC(N)=O','CCCC(=O)NC'),('CCCCCCCCCCCC#N','CCCCCCCCCCCC(N)=O'),('Oc1ccc(O)cc1','COc1ccc(O)cc1'),('O=C1CCCCCCC1','OC1CCCCCCC1')]
 names=tr(['Esterification','N-Methylation','Nitrile → amide','O-Methylation','Ketone reduction'],['羧酸甲酯化','酰胺 N-甲基化','腈 → 伯酰胺','酚 O-甲基化','酮还原'])
 for x,n in zip([.103,.29,.491,.639,.764,.919],tr(['Substitution','Original','Replacement','Cases','Solid larger','Opposed'],['结构替换','原分子','替换后','状态数','固体项较大','方向相反'])):txt(x,.923,n)
 for i,row in enumerate(q.itertuples()):
  y=.875-.073*i;txt(.013,y,names[i],K,9.7,'left');txt(.639,y,format(row.n,','));txt(.39,y,'→',K,13)
  for x,ss in zip([.282,.496],sm[i]):
   draw=rd.MolDraw2DCairo(720,300);o=draw.drawOptions();o.bondLineWidth=7;o.updateAtomPalette({7:(.22,.30,.58),8:(.66,.20,.25)});draw.DrawMolecule(Chem.MolFromSmiles(ss));draw.FinishDrawing()
   from PIL import ImageOps
   im=Image.open(io.BytesIO(draw.GetDrawingText())).convert('RGB');im=im.crop(ImageOps.invert(im).getbbox())
   ex=f.add_axes([x-.086,y-.029,.172,.058]);ex.axis('off');ex.imshow(im)
  for x,val,c in [(.764,row.frequency,B),(.919,row.oppose/row.n,R)]:
   txt(x,y+.007,f'{val:.1%}',c)
   for width,cl in [(1,'#e6e3e7'),(val,c)]:f.add_artist(plt.Line2D([x-.058,x-.058+.116*width],[y-.017]*2,color=cl,lw=2.5,solid_capstyle='butt',transform=f.transFigure))
 a=panel(2,'Which edit gives more opposition?','哪类替换更常出现抵消？')

 a.set_position([.124,.093,.334,.347])
 u=read('anchors').query("sample=='paired'")
 d=u.groupby(['model','OH']).opp.mean().unstack().loc[['U2','HANNA','SAC']]
 print(len(u))
 a.set(xlim=(-6,106),ylim=(-.48,2.55),xticks=[0,25,50,75,100],yticks=[2,1,0],yticklabels=['U2','HANNA','COSMO-SAC'],xlabel=tr('Opposing contributions (%)','固体项与液相项异号率 (%)'))
 a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0,labelsize=9)
 a.grid(axis='x',lw=.5,color='#e6e3e7')
 for i,(v,w) in enumerate(d.values):
  y=2-i
  a.plot([v,w],[y,y],lw=2,c='#bdb6c5',zorder=2)
  for val,co,ma,name in [(v,B,'o',tr('No alcohol OH','无醇羟基')),(w,R,'^',tr('Alcohol OH','含醇羟基'))]:
   a.scatter(val,y,c=co,s=52,marker=ma,zorder=3,label=name if i==0 else None)
   a.text(val,y+.15,f'{val:.1f}',color=co,ha='center',size=9)
 a.legend(loc='lower center',bbox_to_anchor=(.47,1.005),frameon=False,ncol=2,columnspacing=.8,handletextpad=.1,fontsize=9)

 a=panel(3,'','')
 a.set_position([.597,.093,.382,.347])
 h=read('Fig4C')
 assert len(h)==12 and h.partial.sum()==9
 a.set(xlim=(.3,12.7),ylim=(-.48,1.09),xticks=range(1,13),yticks=[-.4,0,.5,1],yticklabels=['−0.4','0','0.5','1'],xlabel=tr('Branch comparison','实测支路对照编号'),ylabel=tr('Log solubility ratio / S','溶解度对数比 / S'))
 a.tick_params(labelsize=9)
 a.axhspan(0,1,color='#E9F2EC',lw=0)
 a.axhline(0,color=K,lw=1.05,zorder=1)
 a.axhline(1,color=M,ls=(0,(4,2)),lw=1,zorder=1)
 for z in h.itertuples():
  col=R if z.partial else B
  a.errorbar(z.plot_id,z.ratio,yerr=[[z.ratio-z.lo],[z.hi-z.ratio]],color=col,fmt='o' if z.partial else 'D',ms=5.7,mec='white',mew=.85,capsize=3,elinewidth=1.6,zorder=4)
  a.scatter(z.plot_id,z.ratio,s=22 if z.partial else 17,marker='o' if z.partial else 'D',c=col,zorder=5)
 for col,m,l in [(B,'D',tr('Order unresolved','排序未定')),(R,'o',tr('Order retained','排序保持'))]:
  a.scatter([],[],s=31,color=col,marker=m,label=l)
 a.legend(loc='lower center',bbox_to_anchor=(.48,1.005),frameon=False,ncol=2,columnspacing=.72,handletextpad=.12,fontsize=9)
 save(4)
