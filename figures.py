import matplotlib

matplotlib.use("Agg")


def render(read, OUT, menthol, fusion, edges, common_stats, metrics, times, sugars):
    import matplotlib.pyplot as plt, numpy as np, pandas as p
    from pathlib import Path

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
        }
    )
    navy, teal, orange = "#455C77", "#00786e", "#C15A21"

    def save(n):
        for ext in ["png", "pdf"]:
            fig.savefig(OUT / ("Figure%d.%s" % (n, ext)), dpi=600)
        plt.close(fig)

    def panels(titles):
        f, ax = plt.subplots(1, 2, figsize=(7, 2.72), layout="constrained")
        for a, t in zip(ax, titles):
            a.set_title(t, loc="left", fontsize=9.5, weight="bold")
            a.grid(axis="y", alpha=0.18)
            a.set_axisbelow(True)
        return f, *ax

    fig, a, b = panels(
        ["a   Liquidus of the menthol mixture", "b   Composition intervals at 0 °C"]
    )
    q = fusion
    d = menthol
    x = np.linspace(0.1, 0.9, 501)
    y = (
        np.maximum(
            1 / (1 / q.TmA - 8.314462618 / q.HA * np.log(x)),
            1 / (1 / q.TmB - 8.314462618 / q.HB * np.log(1 - x)),
        )
        - 273.15
    )
    a.plot(x, y, "--", color=navy, label="Ideal")
    a.plot(d.x, d.T_K - 273.15, "o-", color=teal, ms=4, label="Measured")
    a.axhline(0, color="k", lw=0.6)
    a.set(
        xlabel="Mole fraction of L-menthol", ylabel="Temperature (°C)", ylim=(-12, 38)
    )
    a.legend(frameon=False, loc="upper left", fontsize=8)
    for i, (l, r, c) in enumerate([(q.idealL, q.idealH, navy), (q.obsL, q.obsH, teal)]):
        b.plot([l, r], [i] * 2, lw=7, c=c, solid_capstyle="butt")
        b.plot((l + r) / 2, i, "|", color="white", ms=13)
        b.text((l + r) / 2, i + 0.15, f"{l:.3f}–{r:.3f}", ha="center", color=c)
    b.set(
        xlim=(0.28, 0.61),
        ylim=(-0.5, 1.55),
        yticks=[0, 1],
        yticklabels=["Ideal", "Measured"],
        xlabel="Mole fraction of L-menthol",
    )
    save(1)
    fig, a, b = panels(
        ["a   Substituted side · 219 cases", "b   Retained side · 669 cases"]
    )
    z = edges.query('model=="U2"')
    for ax, k, m in [(a, "L", 0.86), (b, "R", 0.56)]:
        g = z[z.side == k]
        m = max(m, abs(g.obs).max() + 0.04, abs(g.pred).max() + 0.04)
        ax.plot([-m, m], [-m, m], "--", color=navy, lw=1)
        ax.scatter(g.obs, g.pred, s=10, alpha=0.5, color=teal, edgecolors="none")
        ax.axhline(0, lw=0.5, c=navy)
        ax.axvline(0, lw=0.5, c=navy)
        ax.set(
            xlim=(-m, m),
            ylim=(-m, m),
            xlabel="Measured shift in $x_A$",
            ylabel="Predicted shift in $x_A$",
        )
    save(2)
    fig, a, b = panels(
        [
            "a   Width change by transformation",
            "b   Fraction with larger solid contribution",
        ]
    )
    d = read("edits")
    keys = ["nitrile", "ketone", "phenol", "acid", "N-methylation"]
    z = read("edge_counts").set_index("edit")
    z["frac"] = z.dom / z.left
    for i, k in enumerate(keys):
        g = d[d["class"] == k].change.sort_values().values
        a.scatter(g, i + np.linspace(-0.19, 0.19, len(g)), s=14, c=teal)
        a.plot(g.mean(), i, "D", ms=5, c=orange)
        b.barh(i, z.frac[k] * 100, color=navy, height=0.5)
        b.text(
            z.frac[k] * 100 - 2,
            i,
            f"{z.frac[k]:.1%}",
            ha="right",
            va="center",
            color="white",
        )
    a.set(
        yticks=range(5),
        yticklabels=[
            "Nitrile → amide",
            "Ketone → alcohol",
            "Phenol → ether",
            "Acid → ester",
            "N-methylation",
        ],
        xlabel="Mean change in liquid range width",
    )
    a.axvline(0, c=navy, lw=0.8)
    b.set(
        yticks=range(5),
        yticklabels=[""] * 5,
        xlabel="Eligible low-A boundaries (%)",
        xlim=(0, 102),
    )
    save(3)
    from pathlib import Path
    import matplotlib.pyplot as plt, numpy as np, pandas as p

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
        }
    )
    fig, ax = plt.subplots(2, 2, figsize=(7, 5.05), layout="constrained")
    d = common_stats
    colors = ["#455C77", "#C15A21", "#00786e"]
    for a, letter, title in zip(
        ax.flat,
        "abcd",
        [
            "When does the liquid model help?",
            "Choice on 3,054 informative cases",
            "Wall time for 168,327 comparisons",
            "Large losses across 11,322 cases",
        ],
    ):
        a.set_title(
            letter + "   " + title, loc="left", fontsize=9.2, weight="bold", pad=10
        )
        a.grid(axis="y", alpha=0.2)
        a.set_axisbelow(True)
    a = ax[0, 0]
    for i, (k, label) in enumerate([("Sat", "Solid inputs"), ("u2", "Full model")]):
        y = [
            100 * d[(d["sample"] == s) & (d.method == k)].hit.iloc[0]
            for s in ["close", "far"]
        ]
        b = a.bar(
            np.arange(2) + 0.18 * (2 * i - 1), y, 0.345, label=label, color=colors[i]
        )
        a.bar_label(b, fmt="%.1f", fontsize=8, padding=1)
    a.set(
        xticks=[0, 1],
        xticklabels=["D ≤ 0.05\n265 comparisons", "D > 0.05\n1,678 comparisons"],
        ylabel="Direction score (%)",
        ylim=(0, 112),
    )
    a.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=2,
        fontsize=8,
        frameon=False,
    )
    a.set_ylim(0, 133)
    a = ax[0, 1]
    ks = ["solid", "full", "ties", "stress"]
    labels = ["Ideal", "Full U2", "Ties", "Overlap"]
    cs = [navy, orange, teal, "#66548d"]
    for a, arr, lab, limit in [
        (ax[0, 1], 100 * metrics.score, "Direction score (%)", (90, 96)),
        (ax[1, 0], times.median(), "Median time (s)", (0, 15)),
        (ax[1, 1], metrics.costly, "Lost width ≥ 0.05 (count)", (0, 305)),
    ]:
        a.grid(False)
        a.grid(axis="x", alpha=0.18)
        for j, k in enumerate(ks):
            v = arr[k]
            if limit[0]:
                a.scatter(v, j, s=42, c=cs[j])
            else:
                a.barh(j, v, height=0.49, color=cs[j])
            a.text(
                v + 0.023 * np.ptp(limit),
                j,
                (
                    f"{v:.2f}"
                    if limit[0]
                    else f"{v:.3f}" if limit[1] == 15 else f"{v:.0f}"
                ),
                va="center",
                fontsize=8,
            )
        a.set(
            yticks=range(4),
            yticklabels=labels,
            xlabel=lab,
            xlim=limit,
            ylim=(3.6, -0.6),
        )
    save(4)
    a = read("malic")
    b = sugars.query(
        "method.str.startswith('DTA') and abs(ideal)<1e-8 and abs(obs)>=.05",
        engine="python",
    )
    f, (l, r) = plt.subplots(1, 2, figsize=(7, 3), layout="constrained")
    colors = ["#00786e", "#C15A21"]
    l.set_title("a   Malic acid at 40 °C", loc="left", weight="bold", pad=12)
    l.hlines(range(len(a)), a.measured, a.root, color="#abc0c2", lw=2)
    for k, c, t in zip(["measured", "root"], colors, ["Measured", "U2"]):
        l.scatter(
            a[k],
            range(len(a)),
            s=42,
            label=t,
            marker="o" if t == "Measured" else "s",
            color=c,
            zorder=4,
        )
    l.set_yticks(
        range(5), ["Acetonitrile", "2-Propanol", "Ethanol", "1,4-Dioxane", "THF"]
    )
    l.set_xlim(-0.005, 0.209)
    l.set_xlabel("Solute mole fraction")
    l.legend(frameon=False, loc="lower right")
    r.set_title("b   Sugar alcohols at ideal ties", loc="left", weight="bold", pad=12)
    r.plot([-0.13, 0.13], [-0.13, 0.13], ls="--", color="#99aaa9")
    r.axhline(0, color="#889797", lw=0.6)
    r.scatter(b.obs, b.full, color=colors[1], s=32, alpha=0.72)
    r.set(
        xlim=(-0.13, 0.13),
        ylim=(-0.13, 0.13),
        xlabel="Observed change in range",
        ylabel="U2 change in range",
    )
    r.text(-0.12, 0.095, "13 comparisons\nMaximum |prediction| = 0.00253", fontsize=8)
    fig = f
    save(5)
    f, ax = plt.subplots(figsize=(3.25, 1.75))
    f.subplots_adjust(0, 0, 1, 1)
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")
    ax.text(
        0.5,
        0.9,
        "Which partner widens the liquid range?",
        ha="center",
        fontsize=10,
        weight="bold",
    )
    for a0, label in [(0.06, "Ideal tie"), (0.54, "Liquid model")]:
        ax.text(a0 + 0.185, 0.72, label, ha="center", fontsize=9)
        for n, k in enumerate(["B", "C"]):
            y = 0.53 - 0.19 * n
            ax.text(a0, y, k, va="center", fontsize=8)
            ax.plot(
                [a0 + 0.056, a0 + 0.37],
                [y, y],
                color="#e1e5e6",
                lw=7,
                solid_capstyle="butt",
            )
            ax.plot(
                [a0 + 0.056, a0 + (0.26 if a0 < 0.5 else [0.18, 0.34][n])],
                [y, y],
                color=[navy, teal][n],
                lw=7,
                solid_capstyle="butt",
            )
    ax.text(0.5, 0.12, "Increasing mole fraction of A  →", ha="center", fontsize=9)
    for ext in ["pdf", "png"]:
        f.savefig(OUT / ("TOC." + ext), dpi=600)
