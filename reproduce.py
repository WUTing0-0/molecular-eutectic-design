"""Offline reproduction from frozen physical outputs and derived observations."""

import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from equilibrium import saturation, intervals

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = ROOT / "results"


def read(key):
    return pd.read_csv(DATA / (key + ".csv"), float_precision="round_trip")


def sign(v):
    return np.where(abs(v) > 1e-8, np.sign(v), 0.0)


def score(y, obs):
    return 0.5 + 0.5 * sign(y) * np.sign(obs)


def check(name, actual, target):
    if not np.allclose(actual, target, rtol=0, atol=1e-7):
        raise ValueError(f"{name} mismatch: {actual} vs {target}")
    print("PASS", name, actual)


def nested(d):
    """Choose threshold with both publications and compounds removed."""
    rec = d.drop_duplicates("id")
    keys = [{w.fixed, w.B, w.C} for w in rec.itertuples()]
    sources = [{w.doi1, w.doi2} for w in rec.itertuples()]
    thresholds = np.array([0.05, 0.02, 0.10])
    choices = np.column_stack(
        [np.where(abs(d.Sat) <= t, d.u2, d.Sat) for t in thresholds]
    )
    win = (
        (
            score(choices, d.obs.to_numpy()[:, None])
            * (abs(d.obs.to_numpy()[:, None]) >= 0.05)
        )
        .reshape(len(rec), 9, 3)
        .sum(1)
    )
    selected = []
    for i, k in enumerate(keys):
        keep = [
            j
            for j, h in enumerate(keys)
            if h.isdisjoint(k) and sources[j].isdisjoint(sources[i])
        ]
        if not keep:
            raise ValueError("No calibration rows")
        selected.append(win[keep].sum(0).argmax())
    idx = np.repeat(selected, 9)
    return thresholds[idx], choices[np.arange(len(d)), idx]


def main():
    OUT.mkdir(exist_ok=True)
    for line in (DATA / "SHA256SUMS").read_text().splitlines():
        digest, key = line.split()
        if hashlib.sha256((DATA / key).read_bytes()).hexdigest() != digest:
            raise ValueError("Integrity check failed for " + key)
    d = read("ranking").sort_values(["id", "temp"]).reset_index(drop=True)
    check(
        "coverage",
        [len(read("coverage")), len(d), d.id.nunique(), d.common.sum()],
        [13617, 11322, 1258, 7623],
    )
    ref = read("reference").set_index(["key", "temp"])
    sat = {}
    for component in ("B", "C"):
        keys = pd.MultiIndex.from_arrays([d[component], d.temp])
        a = np.exp(np.minimum(0.0, ref.loc[keys].to_numpy()))
        sat[component] = a[:, 0]
        for side, reduce in [("lo", np.min), ("hi", np.max)]:
            column = "stress" + component + side
            values = reduce(a, axis=1)
            np.testing.assert_allclose(d[column], values, atol=1e-12)
            d[column] = values
    delta = sat["C"] - sat["B"]
    np.testing.assert_allclose(d.Sat, delta, atol=1e-12)
    d["Sat"] = delta
    d["cutoff"], d["nested"] = nested(d)
    tie = abs(d.Sat) < 1e-8
    overlap = tie | ((d.stressBlo <= d.stressChi) & (d.stressClo <= d.stressBhi))
    d["ties"] = np.where(tie, d.u2, d.Sat)
    d["stress"] = np.where(overlap, d.u2, d.Sat)
    d["fixed05"] = np.where(abs(d.Sat) <= 0.05, d.u2, d.Sat)
    clear = abs(d.obs) >= 0.05
    check("informative", clear.sum(), 3054)
    t1 = []
    rng = np.random.default_rng(151)
    for name, mask in [
        ("All", clear),
        ("Same paper", d.doi1 == d.doi2),
        ("Gap 0.15", d.gap <= 0.150001),
        ("Gap 0.10", d.gap <= 0.100001),
        ("25 C", d.temp == 25),
    ]:
        q = d[clear & mask]
        s = score(q.nested, q.obs)
        f = score(q.u2, q.obs)
        by = (s - f).groupby(q.fixed).agg(["sum", "size"]).to_numpy()
        boot = by[rng.integers(len(by), size=(5000, len(by)))].sum(axis=1)
        t1.append(
            [
                name,
                len(q),
                s.mean(),
                f.mean(),
                *np.quantile(boot[:, 0] / boot[:, 1], [0.025, 0.975]),
            ]
        )
    pd.DataFrame(t1, columns="subset informative nested full lo hi".split()).to_csv(
        OUT / "Table1.csv", index=False
    )
    check(
        "held-out percentages", np.round(np.array(t1[0][2:4]) * 100, 2), [94.52, 93.83]
    )
    times = read("timings").groupby(["rep", "method"]).seconds.sum().unstack()
    rows = []
    for m, key, mask in [
        ("solid", "Sat", False),
        ("full", "u2", True),
        ("ties", "ties", tie),
        ("stress", "stress", overlap),
        ("nested", "nested", abs(d.Sat) <= d.cutoff),
        ("fixed05", "fixed05", abs(d.Sat) <= 0.05),
    ]:
        loss = (abs(d.obs) - d.obs * sign(d[key])) / 2
        rows.append(
            [
                m,
                score(d[key], d.obs)[clear].mean(),
                np.broadcast_to(mask, len(d)).sum(),
                loss.mean(),
                (loss >= 0.05).sum(),
                times.median().get(m, np.nan),
            ]
        )
    g = pd.DataFrame(
        rows, columns="method score routed loss costly seconds".split()
    ).set_index("method")
    g.drop("stress")[["score", "routed"]].to_csv(OUT / "Table2.csv")
    g.iloc[:4].to_csv(OUT / "Table3.csv")
    check(
        "four scores",
        np.round(g.score.values[:4] * 100, 2),
        [91.55, 93.83, 94.55, 94.76],
    )
    check("large losses", g.costly.values[:4], [247, 178, 163, 150])
    check(
        "median seconds",
        np.round(g.seconds.values[:4], 3),
        [0.091, 11.87, 1.995, 4.579],
    )
    d.to_csv(OUT / "decisions.csv", index=False)
    edges = read("edges")
    e = edges
    e["pred"] = e.u11 - e.u00
    e["solid"] = (e.u10 - e.u00 + e.u11 - e.u01) / 2
    e["liquid"] = e.pred - e.solid
    e["margin"] = np.minimum(
        abs(e.u10 - e.u00) - abs(e.u11 - e.u10), abs(e.u11 - e.u01) - abs(e.u01 - e.u00)
    )
    low = e[e.side == "L"]
    a = low.groupby(["id", "temp"]).margin.min()
    check(
        "order robustness",
        [
            len(a),
            (a > 0).sum(),
            (a > 0.05).sum(),
            read("stress").query("mode=='stress'").allDom.sum(),
        ],
        [219, 198, 146, 113],
    )
    e.to_csv(OUT / "contributions.csv", index=False)
    z = read("external")
    z = z[abs(z.obs) >= 0.05]
    check(
        "external", [len(z), z.A.nunique(), (z.sle * z.obs > 0).sum()], [380, 13, 319]
    )
    sugars = read("sugars")
    h = sugars[sugars.method.str.startswith("DTA") & (abs(sugars.obs) >= 0.05)]
    check(
        "sugar score",
        np.round(
            [
                100 * score(h[k], h.obs).mean()
                for k in ["ideal", "full", "ties", "stress"]
            ],
            2,
        ),
        [88.97, 83.82, 86.76, 86.76],
    )
    menthol = read("menthol")
    q = read("fusion").iloc[0]
    q["idealL"] = 1 - saturation(273.15, q.TmB, q.HB)
    q["idealH"] = saturation(273.15, q.TmA, q.HA)
    q["obsL"], q["obsH"] = intervals(menthol.x, menthol.T_K - 273.15)[0]
    check(
        "Figure 1",
        np.round(q[["idealL", "idealH", "obsL", "obsH"]].values, 3),
        [0.320, 0.460, 0.421, 0.569],
    )
    common_stats = pd.DataFrame(
        [
            [k, m, score(d[m], d.obs)[clear & d.common & mask].mean()]
            for k, mask in [("close", abs(d.Sat) <= 0.05), ("far", abs(d.Sat) > 0.05)]
            for m in ["Sat", "u2"]
        ],
        columns=["sample", "method", "hit"],
    )
    from figures import render

    render(read, OUT, menthol, q, e, common_stats, g, times, sugars)
    print("Wrote results to", OUT)


if __name__ == "__main__":
    main()
    import sys, subprocess
    from pathlib import Path
    subprocess.run([sys.executable, str(Path(__file__).with_name('updated_figures.py'))], check=True)
