"""Recompute S19 and audit possible record reuse. Run with assertions enabled."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
keys = ['doiB', 'doiC', 'idB', 'idC', 'T']
def read(name):
    return pd.read_csv(root / (name + '.csv'))

def bounds(d, extra=0):
    # Hull of two scenarios. Do not add the stress to the compiled uncertainty.
    w = np.log((1+extra)/(1-extra))
    d = d.copy()
    d['L'] = np.minimum(d.lo, d.r-w)
    d['H'] = np.maximum(d.hi, d.r+w)
    g = d.groupby(keys)
    assert g.P.nunique().max() == 1 and (g.sol.nunique() == g.size()).all()
    z = g.agg(a=('L','max'), b=('H','min'), solvents=('sol','size'))
    z = z[z.solvents >= 2].copy()
    z['margin'] = np.minimum(z.a, -z.b)
    pos = z[z.margin > 0].reset_index()
    counts = (len(z), int((z.a > z.b).sum()), len(pos),
              len(pos[['idB','idC']].drop_duplicates()))
    print('groups, separated, bracketed, distinct bracketed pairs:', counts)
    return counts, z

d = read('crystal')
assert len(d)==675 and d.doiB.nunique()==11 and (d.doiB==d.doiC).all()
assert d[['idB','idC']].drop_duplicates().shape[0]==49 and d.sol.nunique()==26
assert (d.lo <= d.r).all() and (d.r <= d.hi).all()
for e, expected in [(0,(256,202,50,11)), (.1,(256,180,36,9)), (.2,(256,122,23,6))]:
    counts, z = bounds(d,e)
    assert counts == expected
    if not e:
        assert z[z.margin>0].reset_index().doiB.nunique()==6
        assert np.isclose(z.reset_index().query("doiB == '10.1021/je800869g' and T==298.15").margin.item(),.457168,atol=1e-6)
        assert counts==bounds(d.assign(lo=-d.hi,hi=-d.lo,r=-d.r))[0]
    assert (z.reset_index().query("doiB=='10.1021/je800869g'").margin > 0).sum() == (7 if e==.2 else 9)
assert bounds(d[d.edit!='exchange'])[0] == (75,66,18,4)
e = read('xrd')
assert len(e)==874 and not (set(d.doiB)&(set(e.doiB)|set(e.doiC)))
assert e[['idB','idC']].drop_duplicates().shape[0]==25
assert bounds(e,.1)[0] == (178,128,9,2)
assert bounds(e,.2)[0][2] == 0

a = read('s31_keys')
points = {(doi.lower(), r.A if r.fixed_solid else getattr(r,j),
           getattr(r,j) if r.fixed_solid else r.A, round(r.T,6))
          for r in a.itertuples() for j in 'BC' for doi in getattr(r,'doi'+j).split('|')}
studies = {k[0] for k in points}
m = read('saturation_extension/matched').rename(columns=dict(soluteB='idB',soluteC='idC',solvent='sol',prior31='prior'))
m['doiB']=m['doiC']=m.doi
x = read('extension/data')
for f, count in [(m,(31,86)),(x,(248,1108))]:
    hit = [any((getattr(r,'doi'+j).lower(),getattr(r,'id'+j),r.sol,round(r.T,6)) in points
               for j in 'BC') for r in f.itertuples()]
    prior = f.doiB.isin(studies) | f.doiC.isin(studies)
    assert (hit==f.seen).all() and (prior==f.prior).all()
    assert (sum(hit),prior.sum())==count
used = studies | set(m.doi) | set(x.doiB) | set(x.doiC)
assert not used.intersection(set(d.doiB)|set(e.doiB)|set(e.doiC))
for f in (d,e):
    keep = ~f.idB.isin(set(m.idB)|set(m.idC)|set(x.idB)|set(x.idC)|set(a.A)|set(a.B)|set(a.C))
    keep &= ~f.idC.isin(set(m.idB)|set(m.idC)|set(x.idB)|set(x.idC)|set(a.A)|set(a.B)|set(a.C))
    print('Both solutes absent from S16, S18 and S31:')
    bounds(f[keep])
case=d[(d.doiB=='10.1021/je800869g') & (d['T']==298.15)]
ref=m[(m.doi=='10.1021/acs.jced.5b00526') & (m['T']==298.15)]
assert len(case)==3 and len(ref)==6
assert set(case.idB)==set(ref.idB) and set(case.idC)==set(ref.idC)
assert ref.solid.nunique()==1 and (ref.r<0).all() and (ref.stressSmin<0).all() and (ref.stressSmax>0).all()
print('Chlorophthalic anhydrides at 298.15 K, nominal S',ref.solid.iloc[0])
print(case[['SolventB','r','lo','hi']].assign(q=case.r-ref.solid.iloc[0]))
print('S16/S18 overlap audit and S19 complete.')
