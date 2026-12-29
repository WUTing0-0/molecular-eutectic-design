"""Annotate all eligible neutral solute keys. Input is the BigSolDB 2.2 solid forms file."""
import pandas as pd,sys
from rdkit import Chem,RDLogger
from pathlib import Path
p=Path(__file__).resolve().parent
RDLogger.DisableLog('rdApp.*')
pat={'nitrile':'[CX2]#N','amide':'[#6][CX3](=O)[NX3]','primary_amide':'[#6][CX3](=O)[NX3H2]','alcohol':'[CX4][OX2H1]','phenol':'c[OX2H1]','ketone':'[#6][CX3](=O)[#6]','ester':'[#6][CX3](=O)[OX2][#6]','acid':'[CX3](=O)[OX2H1]','sulfone':'[#6][SX4](=O)(=O)[#6]'}
s=pd.read_csv(p/'contrasts.csv')
keys=set(s.idB)|set(s.idC)
rows={}
for sm in pd.read_csv(Path(sys.argv[1])/'BigSolDBv2.2_solid_forms.csv').SMILES_Solute.dropna().unique():
 m=Chem.MolFromSmiles(sm)
 if not m:continue
 key=Chem.MolToInchiKey(m)
 if key in keys:
  res={k:int(m.HasSubstructMatch(Chem.MolFromSmarts(v))) for k,v in pat.items()}
  if key in rows:assert rows[key]==res
  rows[key]=res
assert len(rows)==len(keys)
pd.DataFrame(rows).T.sort_index().to_csv(p/'features.csv',index_label='id')
