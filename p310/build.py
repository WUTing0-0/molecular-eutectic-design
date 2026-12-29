"""Optional reconstruction from BigSolDB 2.2 (10.5281/zenodo.22648301).
python build.py <directory holding the three unmodified CSVs>
RDKit, NumPy and pandas required. Only log contrasts and identifiers exported.
"""
from pathlib import Path
from functools import lru_cache
from rdkit import Chem, RDLogger
from itertools import product
import pandas as pd, numpy as np,sys
RDLogger.DisableLog('rdApp.*')
root=Path(sys.argv[1])
d=Path(__file__).resolve().parent
skip=set(pd.read_csv(d/'exclude.csv').doi)
def read(ext):return pd.read_csv(root/('BigSolDBv2.2'+ext+'.csv'))
@lru_cache(None)
def key(s):
 m=Chem.MolFromSmiles(s)
 if not m or '.' in s or any(a.GetFormalCharge() for a in m.GetAtoms()) or not any(a.GetAtomicNum()==6 for a in m.GetAtoms()):return None
 if m.HasSubstructMatch(Chem.MolFromSmarts('[CX3](=O)[OX2H1]')) and m.HasSubstructMatch(Chem.MolFromSmarts('[NX3;!$(NC=O);!$(NS(=O)=O)]')):return None
 return Chem.MolToInchiKey(m)
m=read('_methods')
m=m[(m.solubility_type=='equilibrium')&m.pressure_kPa.between(70,130)&m.method.notna()]
f=read('_solid_forms').merge(m[['doi','method','pressure_kPa']],on='doi',validate='many_to_one')
f=f[(f.phase_change_observed=='none')&(f.solid_phase_control=='xrd_before_after')&f.solid_form.isin(['anhydrate','unspecified','polymorph'])&(f.fusion_enthalpy_source=='DSC')&f.fusion_enthalpy_kJ_mol.between(0,100,inclusive='neither')&f.melting_point_K.notna()&f.decomposition_temperature_K.isna()].copy()
f['id']=f.SMILES_Solute.map(key)
f.doi=f.doi.str.lower()
f=f[f.id.notna()&~f.doi.isin(skip)].drop_duplicates(['doi','id'],keep=False)
a=read('')
a['doi']=a.Source.str.lower()
a=a[a.doi.isin(f.doi)].copy()
a['id']=a.SMILES_Solute.map(key)
a['sol']=a.SMILES_Solvent.map(key)
z=a.merge(f,on=['doi','id','solid_form_label'],validate='many_to_one').rename(columns={'Temperature_K':'T','Solubility(mole_fraction)':'x','melting_point_K':'tm','fusion_enthalpy_kJ_mol':'h','pressure_kPa':'P'})
z=z[z.sol.notna()&(z.sol!=z.id)&(z['T']<z.tm-2)&(z['T']>0)&z.x.between(0,1/1.1,inclusive='neither')].drop_duplicates(['doi','sol','id','T'],keep=False).copy()
print('measurements / solutes / reports',len(z),z.id.nunique(),z.doi.nunique())
T=z['T']
def ref(dt=0,factor=1,cp=0):
 t=z.tm+dt
 return (1000*z.h*factor*(1/t-1/T)+cp*(t/T-1+np.log(T/t)))/8.314462618
z['b']=ref()
corners=[ref(*p) for p in product([-2,2],[.9,1.1],[-50,50])]
# b(t) can have a minimum when t(t-T)=HT/Cp. Include all interior extrema.
for h in [.9,1.1]:
 u=(T+np.sqrt(T*T+4*T*z.h*1000*h/50))/2
 corners.append(np.where((u-z.tm).abs()<=2,ref(u-z.tm,h,50),z.b))
z['lower']=np.min(corners,axis=0)
z['upper']=np.max(corners,axis=0)
z=z[['doi','id','sol','T','P','method','x','b','lower','upper']]
b=z.merge(z,on=['sol','T','P','method'],suffixes=['B','C'])
b=b[(b.idB.str[:14]<b.idC.str[:14])&(b.doiB!=b.doiC)].copy()
g=['idB','idC','doiB','doiC','T']
b=b[b.groupby(g).sol.transform('nunique')>=2].copy()
b['S']=b.bC-b.bB
b['lo']=b.lowerC-b.upperB
b['hi']=b.upperC-b.lowerB
b['r']=np.log(b.xC/b.xB)
print('max retained x',b[['xB','xC']].max().max())
b['stress20']=(b[['xB','xC']].max(axis=1)<1/1.2).astype(int)
b[g+['stress20','P','method','sol','S','lo','hi','r']].sort_values(g+['sol']).to_csv(d/'contrasts.csv',index=False,float_format='%.12g')
