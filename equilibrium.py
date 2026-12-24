"""Binary pure-solid screening. Energies in J/mol, temperatures in K."""

import numpy as np

R = 8.31446261815324


def solid_reference(T, Tm, H, transitions=()):
    if min(T, Tm, H) <= 0:
        raise ValueError("Temperatures and fusion enthalpy must be positive")
    return (
        -(H * (1 / T - 1 / Tm) + sum(h * max(0, 1 / T - 1 / t) for t, h in transitions))
        / R
    )


def saturation(T, Tm, H, transitions=()):
    return np.exp(min(0.0, solid_reference(T, Tm, H, transitions)))


def saturation_range(T, Tm, H, transitions=()):
    values = [
        saturation(T, Tm + dt, H * f, transitions) for dt in (-2, 2) for f in (0.9, 1.1)
    ]
    return min(values), max(values)


def intervals(x, residual):
    """Intervals with piecewise-linear residual <= 0. Do not extrapolate."""
    x, y = np.asarray(x, float), np.asarray(residual, float)
    if (
        x.ndim != 1
        or y.shape != x.shape
        or len(x) < 2
        or not np.all(np.isfinite([x, y]))
        or np.any(np.diff(x) <= 0)
    ):
        raise ValueError("Expected finite data on a strictly increasing grid")
    hit = np.flatnonzero(np.diff(y <= 0))
    roots = x[hit] - np.diff(x)[hit] * y[hit] / np.diff(y)[hit]
    if y[0] <= 0:
        roots = np.r_[x[0], roots]
    if y[-1] <= 0:
        roots = np.r_[roots, x[-1]]
    return roots.reshape(-1, 2)


def sle_intervals(x, ln_gamma, b):
    """Use a supplied log-activity model on an interior grid. No demixing test."""
    x = np.asarray(x)
    if np.any((x <= 0) | (x >= 1)) or np.shape(ln_gamma) != (len(x), 2):
        raise ValueError(
            "Expected interior x and two log activity coefficients per point"
        )
    return intervals(x, np.max(np.log(np.c_[x, 1 - x]) + ln_gamma - b, axis=1))


def stable_spans(x, g, b):
    """Discrete lower hull, longest uninterrupted single-liquid spans.
    x includes 0 and 1, g is dimensionless liquid mixing energy g_mix/RT.
    Only pure end solids, with energies b. A skipped node breaks the span.
    """
    x = np.asarray(x, float)
    g = np.array(g, float, copy=True)
    if (
        x.ndim != 1
        or len(x) < 3
        or x[0] != 0
        or x[-1] != 1
        or np.any(np.diff(x) <= 0)
        or g.shape != x.shape
        or not np.all(np.isfinite([x, g]))
    ):
        raise ValueError("Invalid hull grid")
    g[0] = min(g[0], b[1])
    g[-1] = min(g[-1], b[0])
    h = []
    for k in range(len(x)):
        while len(h) > 1:
            i, j = h[-2:]
            if (g[j] - g[i]) * (x[k] - x[j]) < (g[k] - g[j]) * (x[j] - x[i]):
                break
            h.pop()
        h.append(k)
    liquid = [i for i in h if (i != 0 or b[1] >= 0) and (i != len(x) - 1 or b[0] >= 0)]
    return [
        (x[v[0]], x[v[-1]])
        for v in np.split(liquid, np.flatnonzero(np.diff(liquid) > 1) + 1)
        if len(v) > 1
    ]
