"""Optional. Supply BigSolDBv2.2.csv as the first argument. Requires RDKit."""
import pandas as pd, numpy as np
from rdkit import Chem,RDLogger
from rdkit.Chem import Descriptors as D, rdMolDescriptors as M
from pathlib import Path
RDLogger.DisableLog('rdApp.*')
import sys
base=Path(__file__).resolve().parent
a=pd.read_csv(sys.argv[1],low_memory=False)
c=pd.read_csv(base.parent/'p310/contrasts.csv')
items=set(c.idB)|set(c.idC)|set(c.sol)
rows={}
def scan(names,smi):
 for name,s in a[[names,smi]].drop_duplicates().dropna().itertuples(index=False,name=None):
  m=Chem.MolFromSmiles(s)
  if not m:continue
  k=Chem.MolToInchiKey(m)
  if k not in items or k in rows:continue
  rows[k]=[k,name,Chem.MolToSmiles(m),D.MolLogP(m),M.CalcTPSA(m),M.CalcNumHBD(m),M.CalcNumHBA(m),D.MolWt(m),M.CalcNumAromaticRings(m),m.GetNumHeavyAtoms(),M.CalcNumRotatableBonds(m)]
scan('Compound_Name','SMILES_Solute')
scan('Solvent','SMILES_Solvent')
r=pd.DataFrame(rows.values(),columns='id name smiles logP tpsa hbd hba mw ar heavy rot'.split())
print(len(r),len(items),items-set(rows))
r.to_csv(base/'descriptors.csv',index=False)
