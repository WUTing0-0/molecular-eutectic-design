"""Rebuild both languages of main Figure 4 from the archived plot and data.
Run in the additional checks root. Requires matplotlib, numpy, pandas, Pillow and RDKit.
Windows fonts: Times New Roman and Microsoft YaHei (or equivalent local fonts).
"""
import sys,os
from pathlib import Path
root=Path(sys.argv[1] if len(sys.argv)>1 else '.').resolve()
src=root/'p317/plot4.py'
s=src.read_text('utf8')
s=s.replace('figsize=(7.3,6.4)','figsize=(7.3,7.65)').replace('y-.003,','y+.083,').replace(',.964,',',.966,').replace(',.923,',',.934,').replace('.875-.073*i','.892-.061*i').replace('y-.029,.172,.058','y-.0245,.172,.049').replace("y-.017]*2","y-.014]*2").replace('.093,.334,.347','.269,.334,.262').replace('.093,.382,.347','.269,.382,.262')
s=s.replace('No alcohol OH','No alcoholic OH').replace("'Alcohol OH'","'Alcoholic OH'").replace('Log solubility ratio / S','Log ratio, r / S').replace('溶解度对数比 / S','对数比值  r / S')
s=s.replace(' save(4)',r"""
 # The same two solutes in different solvents. r and S have the same orientation.
 z=pd.read_csv(Path(__file__).resolve().parents[1]/'p311/S9A.csv').sort_values('r')
 assert len(z)==11 and all(z['T']==298.15)
 x=z.iloc[0];w=z.iloc[-1]
 assert x.sol.startswith('RYHBNJ') and w.sol.startswith('LYCAIK')
 e=np.log(1.10/.90)
 assert x.r+e < x.lo < x.S < x.hi < w.r-e < w.r+e < 0
 f.text(.01,.169,'D',size=14)
 a=f.add_axes([.182,.071,.797,.108])
 a.set_xlim(-4.13,.23);a.set_ylim(-.47,1.58)
 a.spines['left'].set_visible(False)
 a.set_yticks([1,0],tr(['1,4-Dioxane','Ethylene glycol'],['1,4-二氧六环','乙二醇']))
 a.tick_params(axis='y',length=0,pad=6,labelsize=9.5)
 a.set_xticks([-4,-3,-2,-1,0],['−4','−3','−2','−1','0'])
 a.set_xlabel(tr('Log solubility ratio,  ln(xC / xB)','溶解度对数比  ln(xC / xB)'),labelpad=2)
 a.set_xlabel(tr('Log solubility ratio,  r','溶解度对数比  r'),labelpad=2)
 a.axvspan(x.lo,x.hi,color='#EDE7F1',lw=0,zorder=0)
 a.axvline(x.S,color=B,ls=(0,(3,2)),lw=1.2)
 a.axvline(0,color=K,lw=1.1)
 for y,u,co,sym,lab in [(1,x,B,'D',tr('Reinforcement','协同增强')),(0,w,R,'o',tr('Partial compensation','部分抵消'))]:
  a.hlines(y,x.S,u.r,color=co,lw=1.1)
  a.errorbar(u.r,y,xerr=e,color=co,fmt=sym,ms=5.4,capsize=3.6,capthick=1.25,elinewidth=2.2)
  a.text((u.r+x.S)*.5,y+.145,lab,color=co,ha='center',va='bottom',fontsize=9.4)
 a.text(x.S,1.016,tr('Solid reference, S','固态参照 S'),color=B,ha='center',va='bottom',transform=a.get_xaxis_transform(),size=9.6)
 a.text(0,1.016,tr('Equal solubility','等溶解度'),ha='right',va='bottom',transform=a.get_xaxis_transform(),size=9.6)
 save(4)""")
assert 'Partial compensation' in s
exec(compile(s,str(src),'exec'),dict(__file__=str(src)))
