"""Optional check against original NIST ThermoML XMLs. Pass a folder containing 10.1016/ and 10.1021/."""
import sys,re,math
from pathlib import Path
import xml.etree.ElementTree as ET
from functools import lru_cache
import pandas as pd
@lru_cache(None)
def parse(doi):
 x=ET.fromstring(re.sub(br' xmlns="[^"]+"',b'',(Path(sys.argv[1])/(doi+'.xml')).read_bytes()))
 names={n.findtext('RegNum/nOrgNum'):n.findtext('sStandardInChIKey') for n in x.findall('Compound')}
 idx={}
 for d in x.findall('PureOrMixtureData'):
  block=int(d.findtext('nPureOrMixtureDataNumber'))
  ids=[n.findtext('RegNum/nOrgNum') for n in d.findall('Component')]
  for pr in d.findall('Property'):
   if pr.findtext('.//ePropName')!='Activity coefficient' or pr.findtext('.//eMethodName')!='Chromatography':continue
   i=pr.findtext('Property-MethodID/RegNum/nOrgNum')
   j=next(a for a in ids if a!=i)
   number=pr.findtext('nPropNumber')
   for row in d.findall('NumValues'):
    pv=row.find("PropertyValue[nPropNumber='"+number+"']")
    if pv is None:continue
    vals={}
    for v in d.findall('Constraint'):
     vals[v.find('ConstraintID/ConstraintType')[0].tag]=(float(v.findtext('nConstraintValue')),v.findtext('.//nOrgNum'))
    for v in row.findall('VariableValue'):
     rule=d.find("Variable[nVarNumber='"+v.findtext('nVarNumber')+"']")
     vals[rule.find('VariableID/VariableType')[0].tag]=(float(v.findtext('nVarValue')),rule.findtext('.//nOrgNum'))
    if 'ePressure' in vals or 'eComponentComposition' not in vals:continue
    z,k=vals['eComponentComposition']
    if not ((k==i and z==0) or (k==j and z==1)):continue
    u=pv.findtext('CombinedUncertainty/nCombExpandUncertValue')
    if u is None:continue
    assert pr.findtext('.//ePropPhase')=='Liquid'
    ix=(block,names[i],names[j],vals['eTemperature'][0],pr.findtext('eStandardState'))
    assert ix not in idx
    idx[ix]=float(pv.findtext('nPropValue')),float(u)
 return idx
data=pd.read_csv(Path(__file__).resolve().parent/'dilution.csv')
for row in data.itertuples():
 idx=parse(row.doi)
 b,u=idx[row.blockB,row.idB,row.sol,row.T,row.ref]
 c,v=idx[row.blockC,row.idC,row.sol,row.T,row.ref]
 assert abs(math.log((b-u)/(c+v))-row.lo)<1e-10 and abs(math.log((b+u)/(c-v))-row.hi)<1e-10
print('Verified paired bounds against ThermoML',len(data))
