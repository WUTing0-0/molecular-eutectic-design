"""Independent paired solvent check, using log mole-fraction contrasts."""
from pathlib import Path
import pandas as pd
import numpy as np

d=pd.read_csv(Path(__file__).with_name("contrast.csv"))
assert len(d)==24 and not d.duplicated(["solvent","K"]).any()
for T,g in d.groupby("K"):
    a=g.set_index("solvent")
    m=a.loc["Methanol"]
    c=a.loc["Acetonitrile"]
    delta=c.log_ratio-m.log_ratio
    print(T, "positive ratios on log scale",sum(g.log_ratio>0),
          "acetonitrile minus methanol",delta,
          "one-SD corner bounds",c.minus-m.plus,c.plus-m.minus)
    assert np.isclose(delta,1.46127 if T<300 else 1.28493,atol=1e-4)
    # Illustrative fusion-only reference, without Cp or transition terms
    def b(tm,h):
        return h*1000*(1/tm-1/T)/8.314462618
    scenarios=[b(tc,hc)-b(tb,hb) for tc,hc in [(453.1,29.6),(453.5,34.64)]
               for tb,hb in [(484.9,32.8),(484.7,25.6),(480.7,29.1),(483.3,34.63)]]
    print("fusion-only range",min(scenarios),max(scenarios))
    print("nominal fusion contrast",b(453.5,34.64)-b(483.3,34.63))
