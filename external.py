"""Optional reconstruction. python external.py path_to_thermoml
Download the three XMLs from https://trc.nist.gov/ThermoML/{doi}.xml.
Supply the DOI directory hierarchy or rename files 109_raw.xml ... 111_raw.xml.
Derived contrasts only; see EXTENSION.md for attribution and limits.
"""
from pathlib import Path
import re,sys,itertools
import xml.etree.ElementTree as ET
import numpy as np,pandas as pd
from math import log
root=Path(sys.argv[1] if len(sys.argv)>1 else '.')
def sets(i,suffix):
    doi='10.1016/j.fluid.'+suffix
    p=root/(doi+'.xml')
    if not p.exists():p=root/f'{i}_raw.xml'
    r=ET.fromstring(re.sub(br' xmlns="[^"]+"',b'',p.read_bytes()))
    assert r.findtext('.//sDOI')==doi
    return {int(b.findtext('nPureOrMixtureDataNumber')):b for b in r.findall('PureOrMixtureData')}
def vu(row):
    return tuple(float(row.findtext('.//'+k)) for k in ('nPropValue','nCombExpandUncertValue'))
R=8.314462618
f=sets(109,'2015.06.015')
data={}
for i,(k,t) in enumerate(zip([23,26,29,33,35,38],[4,7,10,13,16,20])):
    b=f[k]
    assert b.findtext('Variable//nOrgNum')=='1' and b.findall('PhaseID')[1].findtext('.//nOrgNum')==str(i+2)
    a=np.array(sorted([(vu(v)[0],1-float(v.findtext('.//nVarValue')),vu(v)[1]) for v in b.findall('NumValues') if float(v.findtext('.//nVarValue'))>0]))
    assert np.all(np.diff(a[:,1])>0) and np.allclose(a[:,2],0.7)
    data[('acid' if i<3 else 'alcohol')+str(10+2*(i%3))]=(k,a,*vu(f[t]),*vu(f[t+1]))
def limits(d,T):
    _,a,tm,dt,h,dh=d
    def term(j,c):
        m=tm+j*dt
        return -(h+j*dh)*1000/R*(1/T-1/m)+c/R*(m/T-1-log(m/T))
    assert tm-dt>T
    # max possible Cp correction over the entire Tm bracket
    cp=term(1,50)-term(1,0)
    return np.log(np.interp([T,T-.7,T+.7],a[:,0],a[:,1])),[term(j,0) for j in [0,1,-1]],cp
out=[]
for B,C in itertools.combinations(data,2):
    lo=max(data[j][1][0,0] for j in (B,C))
    hi=min(data[j][1][-1,0] for j in (B,C))
    if hi<=lo:continue
    T=(lo+hi)/2
    (x,xl,xh),(b,bl,bh),cb=limits(data[B],T)
    (y,yl,yh),(c,cl,ch),cc=limits(data[C],T)
    r=y-x;S=c-b
    bracket=T-.7>=lo and T+.7<=hi
    def br(d):
        a=d[1];return log(max(a[a[:,0]<=T-.7,1])),log(min(a[a[:,0]>=T+.7,1]))
    lb,hb=br(data[B]);lc,hc=br(data[C])
    out.append(dict(rawlo=lc-hb,rawhi=hc-lb,B=B,C=C,setB=data[B][0],setC=data[C][0],T_K=T,r=r,S=S,q=r-S,bracket=bracket,
                    rlow=yl-xh if bracket else None,rhigh=yh-xl if bracket else None,
                    Slow=cl-bh,Shigh=ch-bl,cp=cb+cc))
pd.DataFrame(out).to_csv('triolein_check.csv',index=False,float_format='%.12g',lineterminator='\n')
print('SLE',sum(len(d[1]) for d in data.values()),len(out))
out=[]
for article,bins,plan in [(110,sets(110,'2009.11.004'),[(10,14),(11,15)]),(111,sets(111,'2018.04.004'),[(1,2),(1,3),(2,3)])]:
    def extract(k):
        b=bins[k]
        assert b.findtext('.//ePropName')=='Activity coefficient'
        axes={v.findtext('nVarNumber'):v.findtext('VariableID/VariableType/*') for v in b.findall('Variable')}
        con={v.findtext('ConstraintID/ConstraintType/*'):float(v.findtext('nConstraintValue')) for v in b.findall('Constraint')}
        a={}
        for row in b.findall('NumValues'):
            v=dict(con)
            for u in row.findall('VariableValue'):v[axes[u.findtext('nVarNumber')]]=float(u.findtext('nVarValue'))
            x=v['Mole fraction']
            if article==110:x=1-x # always the hydrocarbon fraction, even for the common component
            g,e=vu(row)
            assert g>e>0
            a.setdefault(v['Temperature, K'],[]).append([x,log(g),log(g-e),log(g+e)])
        def pool(rows):
            d=np.array(sorted(rows))
            return np.array([[x,g[:,1].mean(),g[:,2].min(),g[:,3].max()] for x in np.unique(d[:,0]) for g in [d[d[:,0]==x]]])
        return {t:pool(arr) for t,arr in a.items()}
    for B,C in plan:
        u=extract(B);v=extract(C)
        for T in sorted(u.keys()&v.keys()):
            a=u[T];b=v[T]
            assert all(np.all(np.diff(d[:,0])>0) for d in (a,b))
            for i in range(1,10):
                x=i/10
                if not all(d[0,0]<=x<=d[-1,0] for d in (a,b)):continue
                def interp(d):return [np.interp(x,d[:,0],d[:,j]) for j in [1,2,3]]
                g,l,h=interp(a);k,m,n=interp(b)
                out.append(dict(reference=article,setB=B,setC=C,T_K=T,partner_x=x,
                       species='common' if B==11 else 'partner',logRatio=g-k,low=l-n,high=h-m))
pd.DataFrame(out).to_csv('liquid_check.csv',index=False,float_format='%.12g',lineterminator='\n')
