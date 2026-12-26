"""Common and run-specific offsets for the 250 micrometre hot wire.
Independent extraction with two ticks and B-spline interpolation. Captions,
frame coordinates and source versions in README.md. No data redistributed.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import argparse
import json
from collections import defaultdict
from math import fsum, log, log10
from pathlib import Path

import fetch
import numpy as np
import pymupdf
from scipy.interpolate import make_interp_spline
from scipy.optimize import brentq, minimize_scalar

if not __debug__:
    raise RuntimeError("Assertions are required")
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--data", type=Path, required=True)
parser.add_argument("--audit", type=Path, help="Optional audit.json from analyse.py")
args = parser.parse_args()
S = args.data
fetch.verify(S, subset="bars")
rs = [6699, 14768, 22892, 30969, 37558]
dns = [495.6, 1132.2, 1972, 3026.8, 6006.4, 12054.5]
heights = []
curves = []
for t in [500, 1140, 2000, 3000, 6000, 12000]:
    x, v = np.loadtxt(S / f"Pipe_profiles_Retau{t}.dat", comments="%", usecols=(0, 3), unpack=True)
    i = max((j for j, z in enumerate(x) if 5 <= z <= 40), key=lambda j: v[j])
    l = (v[i - 1] - v[i]) / (x[i - 1] - x[i])
    h = (v[i + 1] - v[i]) / (x[i + 1] - x[i])
    a = (h - l) / (x[i + 1] - x[i - 1])
    b = h - a * (x[i + 1] - x[i])
    heights.append(v[i] - b * b / (4 * a))
    curves.append(make_interp_spline(x, v))


def regression(n, law):
    f = log if law == "log" else lambda x: x ** (-0.25)
    xx = [f(z) for z in dns[:n]]
    cent = fsum(xx) / n
    p = heights[:n]
    slope = fsum((z - cent) * y for z, y in zip(xx, p)) / fsum((z - cent) ** 2 for z in xx)
    return lambda x: fsum(p) / n + slope * (f(x) - cent)


def offset(x, r, n):
    if r >= dns[n - 1]:
        return max(curves[n - 1](x)) - heights[n - 1]
    j = next(j for j, z in enumerate(dns[:n]) if z >= r)
    B = log10(r / dns[j - 1]) / log10(dns[j] / dns[j - 1])
    return max((1 - B) * (curves[j - 1](x) - heights[j - 1]) + B * (curves[j](x) - heights[j]))


def marks(doc, page, top, bot, legend, x0, dx):
    # Use only FIRST and LAST real tick for x instead of the 5-tick fit.
    groups = defaultdict(list)
    lines = doc[page - 1].get_drawings()
    candidates = [
        g["rect"].x0
        for g in lines
        if g["rect"].width < 0.003
        and 1.2 < g["rect"].height < 2.3
        and abs(g["rect"].y1 - bot) < 0.02
    ]
    start, stop = [min(candidates, key=lambda s: abs(s - t)) for t in (x0, x0 + 4 * dx)]
    for g in lines:
        b = g["rect"]
        color = g["color"]
        if color is None or max(color) - min(color) < 0.2 or not (top < b.y0 < b.y1 < bot):
            continue
        if abs(b.width - 4.5) > 0.06 or abs(b.height - 6) > 0.08:
            continue
        px = (b.x0 + b.x1) / 2
        py = (b.y0 + b.y1) / 2
        if abs(px - legend) < 0.04 and py < top + 37:
            continue
        x = 10 ** (4 * (px - start) / (stop - start))
        v = 11 - 9 * (py - top) / (bot - top)
        groups[tuple(round(c, 2) for c in color)].append((x, v))
    # Increasing run order from blue to red. Cyan has the highest blue.
    rows = list(groups.items())
    rows.sort(
        key=lambda kv: (
            kv[0][0] > 0.25,
            kv[0][1] if kv[0][0] <= 0.25 else kv[0][0],
            kv[0][0] + kv[0][1] / 2,
        )
    )
    assert [len(v) for _, v in rows] == [45, 45, 45, 44, 45]
    return [np.array(sorted(v)).T for _, v in rows]


def endpoints(doc, args):
    page, top, bot, left, base = args
    shafts = defaultdict(list)
    for g in doc[page - 1].get_drawings():
        b = g["rect"]
        if (
            b.x0 > left
            and top - 1 <= b.y0 < bot
            and b.height > 0.3
            and b.width < 0.004
            and g["color"]
            and 1.9 < sum(g["color"]) < 2.07
        ):
            shafts[round(b.x0, 3)].extend([b.y0, b.y1])
    assert all(len(pts) == 4 for pts in shafts.values())
    per = (11 - base) / (bot - top)
    return np.array(
        [[11 - per * (max(z) - top), 11 - per * (min(z) - top)] for _, z in sorted(shafts.items())]
    ).T, per


with pymupdf.open(S / "fior.pdf") as doc:
    raw = marks(doc, 88, 411.056, 555.093, 330.79, 192.014, 48.091)
    corrected = marks(doc, 89, 426.560, 571.446, 332.17, 190.586, 48.375)
    bars = [
        endpoints(doc, row)
        for row in [
            (141, 277.833, 379.362, 311.494, 2),
            (141, 477.200, 578.730, 311.494, 3),
            (142, 143.586, 245.229, 311.317, 3),
            (142, 328.094, 430.086, 310.78, 0),
            (143, 143.889, 245.420, 311.483, 3),
        ]
    ]
obs = []
for (xr, v), (x, w), ((lo, hi), units), r in zip(raw, corrected, bars, rs):
    keep = (x >= 5) & (x <= 40)
    assert np.all(keep == ((xr >= 5) & (xr <= 40))) and np.all((lo < v) & (hi > v))
    obs.append((r, x[keep], keep, v, w, lo, hi, units))
assert sum(len(z[2]) for z in obs) == 224 and sum(len(z[1]) for z in obs) == 83


# Independent inverse test for ordinate budget. For each candidate
# solve for the smallest positive/negative magnitude to cross the target.
# Upward needs any one candidate, downward must accommodate every point.
def allowed(z, sgn, target, keep, use, v, w, lo, hi, units):
    dv = 9 * z / 144.037
    dw = 9 * z / 144.886
    db = z * units
    v1 = v + dv
    cap = hi + db
    delta = np.maximum(0.0, sgn * (target - w) - dw)
    residual = cap - sgn * delta
    ratio = np.divide(delta, residual, out=np.full_like(delta, np.inf), where=residual > 0)
    demand = np.maximum(delta / v1, ratio)
    if sgn == 1:
        return np.min((cap / (v - dv) - 1)[use]) - np.min(demand[keep])
    return np.min((1 - (lo - db) / v1)[use]) - np.max(demand[keep])


def reference():
    if args.audit:
        return json.loads(args.audit.read_text(encoding="utf-8"))
    from bounds import suite
    from measure import hotwire
    from physics import RT, Profile, fit

    profiles = [Profile(S, j) for j in range(len(RT))]
    hot = hotwire(S)[0]
    coefficients = {
        key: fit(RT[:n], [p.pk["qP"] for p in profiles[:n]])
        for key, n in [("BG", 6), ("BF", 5), ("BE", 4)]
    }
    groups, common = suite(profiles, hot, coefficients)
    return {"gains": groups, "common_gain": common}


state = reference()
diff = defaultdict(list)


def check(k, a, b, tol=1e-6):
    diff[k].append(abs(a - b))
    assert abs(a - b) < tol, (k, a, b)


cnt = 0
for name, n in [("BE", 4), ("BF", 5), ("BG", 6)]:
    for scope in ("window", "all"):
        key = name + "_" + scope
        for law in ["log", "pow"]:
            base = regression(n, law)
            fit = []
            cutoff = []
            delta = []
            errs = []
            left = []
            right = []
            for j, (r, x, m, v, w, lo, hi, units) in enumerate(obs):
                use = m if scope == "window" else np.full(len(v), True)
                peak = lambda g, v=v, w=w, m=m: max((w + v * g)[m])
                # Evaluate individual bar residuals directly and find both roots.
                slack = lambda g, v=v, lo=lo, hi=hi, use=use: float(
                    min(np.minimum((1 + g) * v - lo, hi - (1 + g) * v)[use])
                )
                left.append(brentq(slack, -0.9, 0, xtol=1e-14))
                right.append(brentq(slack, 0, 0.9, xtol=1e-14))
                row = state["gains"][key][j]
                check("min g", left[-1], row["g_min"], 1e-9)
                check("max g", right[-1], row["g_max"], 1e-9)
                check("low peak", peak(left[-1]), row["lower"], 1e-8)
                check("high peak", peak(right[-1]), row["upper"], 1e-8)
                pure = base(r) + offset(x, r, n)
                cutoff.append(
                    slack(brentq(lambda g, peak=peak, pure=pure: peak(g) - pure, -0.9, 0.9)) >= 0
                )
                delta.append(abs(pure - (base(r) + offset(x, r, 6))))
                for suffix, goal in [
                    ("grid", base(r) + offset(x, r, 6)),
                    ("ideal", base(r)),
                    ("cutoff", pure),
                ]:
                    q = row[law + "_" + suffix]
                    g = brentq(lambda z, peak=peak, goal=goal: peak(z) - goal, -0.9, 0.9)
                    ok = slack(g) >= 0
                    bad = int(sum((((1 + g) * v < lo) | ((1 + g) * v > hi))[use]))
                    assert q["fits"] == ok and q["outside"] == bad, (
                        key,
                        j,
                        law,
                        suffix,
                        bad,
                        q["outside"],
                    )
                    check("target", goal, q["goal"], 2e-5)
                    check("needed g", g, q["g"], 4e-6)
                    if suffix == "grid":
                        fit.append(ok)
                        errs.append(lambda z, peak=peak, goal=goal: peak(z) - goal)
                    test = (
                        lambda z, data=(1 if g >= 0 else -1, goal, m, use, v, w, lo, hi, units): (
                            allowed(z, *data)
                        )
                    )
                    assert (test(0.1) >= 0) == q["fits_01pt"]
                    threshold = 0 if test(0) >= 0 else brentq(test, 0, 1)
                    check("critical pt", threshold, q["first_shift_pt"][1], 0.0001)
                    cnt += 1
            expected = state["common_gain"][key][law + "_grid"]
            sol = minimize_scalar(
                lambda z, errs=errs: max(abs(f(z)) for f in errs),
                bounds=(max(left), min(right)),
                method="bounded",
                options={"xatol": 1e-14},
            )
            assert sol.success
            check("shared g", sol.x, expected["g"], 4e-6)
            check("shared error", sol.fun, expected["minimax"], 2e-5)
            pattern = lambda lst: "".join("Y" if f else "-" for f in lst)
            print(
                key,
                law,
                "baseline shape, fit cutoff",
                pattern(fit),
                "also cut off DNS shapes",
                pattern(cutoff),
                "max target change",
                f"{max(delta):.9f}",
            )
print(
    "Grid+ideal+cutoff tests",
    cnt,
    "using 224 original points. Common minimax fits 12. Max discrepancies:",
)
for k, row in diff.items():
    print(k, format(max(row), ".5g"))
assert cnt == 180
print("Training, law, min, max, max abs, midpoint, half range in percent")
factor = 9 / (571.446 - 426.560)


def correction(tag, law, drift=None):
    """Compute each required offset afresh, with a signed displacement in pt.
    Positive here means increasing the reported corrected variance.
    """
    n = {"BF": 5, "BG": 6}[tag]
    base = regression(n, law)
    ans = []
    for j, (r, x, m, v, w, lo, hi, _) in enumerate(obs):
        target = base(r) + offset(x, r, 6)
        ordinate = w[m] + factor * (0 if drift is None else drift[j])
        candidates = (target - ordinate) / v[m]
        i = int(np.argmin(candidates))
        g = candidates[i]
        if drift is None:
            check("gain", g, state["gains"][tag + "_all"][j][law + "_grid"]["g"], 4e-6)
        assert np.all((lo <= (1 + g) * v) & ((1 + g) * v <= hi))
        ans.append((g, v[m][i], i))
    return np.array(ans)


def extrema(g):
    return np.array([np.max(abs(g)), (max(g) - min(g)) / 2])


def test_budget(tag):
    rows = {}
    for law in ("log", "pow"):
        g = correction(tag, law)[:, 0]
        top, half = extrema(g)
        mid = (min(g) + max(g)) / 2
        print(tag, law, *[f"{v * 100:.7f}" for v in (min(g), max(g), top, mid, half)])
        # Cross-check by optimizing a common centre numerically.
        for z in (0, 0.01, 0.015, 0.016, 0.017, 0.02, 0.03):
            cap = max(half, top - z)
            trial = np.clip(mid, -z, z)
            assert abs(np.max(abs(g - trial)) - cap) < 1e-12
            if z > 0:
                sol = minimize_scalar(
                    lambda t, g=g: np.max(abs(g - t)),
                    bounds=(-z, z),
                    method="bounded",
                    options={"xatol": 1e-15},
                )
                assert sol.success and abs(sol.fun - cap) < 1e-8
        rows[law] = top, half
    return rows["log"], rows["pow"]


def enclose(tag, law, pt):
    """All corrected ordinates move by up to pt. Raw data and targets fixed."""
    low = correction(tag, law, [pt] * 5)[:, 0]
    high = correction(tag, law, [-pt] * 5)[:, 0]
    assert np.all(low <= high)
    # All offsets in these intervals respect all bars, by monotonicity.
    return low, high


def uncertainty_BF():
    ranges = []
    for law in ("log", "pow"):
        lo, hi = enclose("BF", law, 0.1)
        caps = max(max(lo), -min(hi)), max(max(hi), -min(lo))
        half = (max(lo) - min(hi)) / 2, (max(hi) - min(lo)) / 2
        print(
            "BF 0.1 pt", law, "max abs, half range (%)", *(f"{v * 100:.6f}" for v in caps + half)
        )
        ranges.append((caps, half))
    (m1, h1), (m2, h2) = ranges
    assert m1[1] < m2[0] and h2[1] < h1[0]
    lower, upper = m2[0] - h1[1], m2[1] - h1[0]
    assert 0.0152 < lower < upper < 0.0179
    print("BF switching-budget enclosure (%)", lower * 100, upper * 100)


def shared_BG():
    # In this neighbourhood every maximizing run and every minimizing run
    # is fixed. Both laws choose the SAME sample at the common minimum.
    radius = 0.06
    active = {}
    for law, jmax in (("log", 4), ("pow", 0)):
        lo, hi = enclose("BG", law, radius)
        assert lo[jmax] > max(np.delete(hi, jmax))
        assert hi[1] < min(np.delete(lo, 1))
        values = correction("BG", law)
        for j in (jmax, 1):
            r, x, m, v, w, *_ = obs[j]
            raw = v[m]
            target = regression(6, law)(r) + offset(x, r, 6)
            q = (target - w[m]) / raw
            jwin = int(values[j, 2])
            assert q[jwin] + radius * factor / raw[jwin] < min(
                np.delete(q - radius * factor / raw, jwin)
            )
        active[law] = values
    u, v = active["log"], active["pow"]
    assert u[1, 2] == v[1, 2]
    # Common-minimum displacement cancels, leaving just the two maxima.
    gap = 2 * (extrema(v[:, 0])[1] - extrema(u[:, 0])[1])
    switch = gap / (factor * (1 / u[4, 1] + 1 / v[0, 1]))
    assert 0 < switch < radius
    print("BG threshold at fitted inputs (pt)", switch)
    for z in (0, switch, radius):
        shift = [z, 0, 0, 0, -z]
        dlog = extrema(correction("BG", "log", shift)[:, 0])[1]
        dpow = extrema(correction("BG", "pow", shift)[:, 0])[1]
        print("BG displacement (pt), half ranges (%)", z, dlog * 100, dpow * 100)
        assert (
            abs(dlog - dpow) < 1e-12 if z == switch else (dlog < dpow if z == 0 else dlog > dpow)
        )


(m_log, h_log), (m_pow, h_pow) = test_budget("BF")
assert m_log < m_pow and h_log > h_pow
print("BF switching budget (%)", 100 * (m_pow - h_log))
(m_log, h_log), (m_pow, h_pow) = test_budget("BG")
assert m_log < m_pow and h_log < h_pow
uncertainty_BF()
shared_BG()
print("PASS: all 180 inversions, 12 common-gain checks and the offset comparisons")
