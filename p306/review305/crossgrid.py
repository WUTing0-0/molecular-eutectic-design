"""Cross-check the two grids and chart inputs. Run in review305 next to extension/."""
import pandas as pd,numpy as np
from pathlib import Path
root=Path(__file__).resolve().parent
e=root.parent/'extension'
a=pd.read_csv(e/'anchors.csv')
assert a.groupby(['model','OH']).opp.size().tolist()==[237,79]*3
assert a.groupby(['model','OH']).opp.mean().round(1).tolist()==[11.6,86.,54.3,39.2,4.9,90.5]
b=pd.read_csv(e/'F4_weights.csv'); assert b.n[1:].sum()==48624
assert (100*b['oppose'][1:]/b.n[1:]).round(1).tolist()==[35.8,33.8,32.7,34.8,60.6]
w=pd.read_csv(e/'windows.csv');t=pd.read_csv(root/'all_high.csv.gz')
r=pd.read_csv(e/'regimes.csv')
s=pd.read_csv(e/'scores.csv').query('model=="u2"')
assert r[r.id.isin(s.id)].highN.sum()==len(t)
assert len(w)==13617 and w.id.nunique()==1513
assert (w.groupby('zone_all').resolved_all.sum()==[388,1224,2256]).all()
assert (w.groupby('zone_all').size()==[4066,5732,3819]).all()
q=w[w.common&(w.zone_all=='above')]
assert len(q)==2688 and q.id.nunique()==524
a=q[['obs','u2','hanna','sac']].abs().groupby(q.id).mean().mean()
assert a.round(4).tolist()==[.0149,.0078,.0097,.0119]
j=w[w.common].merge(t,left_on=['id','temp'],right_on=['id','T'],suffixes=['_w','_t'],validate='one_to_one')
assert len(j)==387 and j.id.nunique()==183 and (j.zone_all=='above').all()
for x in ['obs','u2','hanna','sac']:
 a,b=[j.obs,j.delta] if x=='obs' else (j[x+'_w'],j[x+'_t'])
 assert np.max(abs(a-b))<1e-9
print('Figure 4A/B group counts, Figure 5C denominators and high-temperature contrasts checked. Shared: 387 states, 183 pairs.')
