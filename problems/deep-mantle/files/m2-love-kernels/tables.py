"""Print signed shell integrals and check the continuous weight comparisons.

Curve CSV is for plotting only. All integrals come from panel enclosures.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
import csv
import json
from itertools import pairwise
from pathlib import Path

from flint import arb, arb_poly, fmpq
from kernel import NAMES, Transfer, integrate
from optimal import L1

SOURCE = (
    Path(__file__).resolve().parents[1]
    / "deep-mantle-stoneley-kernel-weights"
    / "kernels_summary.json"
)


def report(y, panels):
    print("M2 h,k,m,I,U,l", *[x.str(21) for x in y])
    for name, x, r in zip(
        "hkl", (y[0], y[1], y[5]), ("0.603741", "0.298231", "0.084010"), strict=True
    ):
        print(name, "relative to eq.6 percent", ((x / arb(r) - 1) * 100).str(10))
    print("M2 integrals", *NAMES)
    for a, b in list(pairwise((0, 100, 200, 391, 667, 1050, 2891))) + [
        (100, 391),
        (0, 200),
        (0, 391),
        (0, 667),
        (0, 2891),
    ]:
        line = integrate(panels, a, b)
        assert all(q.rad() < arb("1e-30") for q in line)
        print(a, b, *[v.str(13) for v in line])
    for top in [391, 667]:
        a, b, c = [integrate(panels, 0, H) for H in [100, 200, top]]
        for i in [0, 1, 4, 5, 6, 7]:
            print(
                top,
                NAMES[i],
                "w",
                (a[i] / c[i]).str(13),
                (b[i] / c[i]).str(13),
                "0.6/-0.2 percent, raw",
                ((4 * a[i] - c[i]) / 500).str(10),
            )
    d = json.loads(SOURCE.read_text(), parse_float=arb)
    print("GavinNull K0 rho and K2 rho_gen_mean, 100 200")
    assert len(d["modes"]) == 8
    for row in d["modes"]:
        vals = row["shell_integrals_uHz_per_unit_dlnm"]
        ratios = []
        for k in [vals["K0"]["rho"], vals["K2"]["rho_gen_mean"]]:
            ratios.extend(k["h0_" + str(h)] / k["h0_391"] for h in [100, 200])
        print(row["mode"], *[v.str(10) for v in ratios])


def sign_on(panels, weights, a, b, sgn):
    # Check a linear combination on the entire specified interval, including
    # both traces of each internal jump. No interval derivatives.
    count = 0
    assert a < b and panels[0].left <= a and b <= panels[-1].right
    for p in panels:
        l = max(a, p.left)
        r = min(b, p.right)
        if l >= r:
            continue
        q = sum((p.kernels[i] * v * sgn for i, v in weights.items()), arb_poly([]))
        d = p.right - p.left
        todo = [((l - p.left) / d, (r - p.left) / d, 0)]
        while todo:
            u, v, n = todo.pop()
            t = (u + v) / 2
            if q(arb(t) + arb(0, arb((v - u) / 2).upper())) > 0:
                count += 1
                continue
            assert n < 70, (u, v, n)
            todo.extend([(u, t, n + 1), (t, v, n + 1)])
    assert count
    return count


def strict_signs(panels, cuts):
    for i, z in enumerate(cuts):
        a = fmpq(z, 10**6)
        b = a + fmpq(1, 10**6)
        n = sign_on(panels, {i: 1}, 0, a, -1)
        n += sign_on(panels, {i: 1}, b, 2891, 1)
        print(NAMES[i], "zero confined to", a, b, "km, sign leaves", n)
    for i in [5, 6]:
        print(NAMES[i], "positive leaves", sign_on(panels, {i: 1}, 0, 2891, 1))


def cumulative(panels, H):
    a, b = integrate(panels, 0, H)[:2]
    l = [1 / a, -1 / b]
    total, n = L1(panels, H, l, 0)
    print("full L1", H, total.str(19), "leaves", n)
    assert total.rad() < arb("1e-20")

    def diff(d):
        u, v = integrate(panels, 0, d)[:2]
        return u / a - v / b

    def slope(x, y, sgn):
        return sign_on(panels, {0: l[0], 1: l[1]}, x, y, sgn)

    # In short transition regions, enclose D(x) over each 1 km segment by
    # enclosing its full derivative there and adding D at the left edge.
    def values(left, right, sgn):
        for i in range(left, right):
            d0 = diff(i)
            for p in panels:
                if p.right <= i or p.left >= i + 1:
                    continue
                q = p.kernels[0] * l[0] + p.kernels[1] * l[1]
                # Bound every possible slope on this 1 km segment,
                # independently for each panel intersecting it.
                u = max(fmpq(i), p.left)
                v = min(fmpq(i + 1), p.right)
                t = arb((u + v - 2 * p.left) / (2 * (p.right - p.left))) + arb(
                    0, arb((v - u) / (2 * (p.right - p.left))).upper()
                )
                assert d0 * sgn > q(t).abs_upper()

    if H == 391:
        slope(0, 120, 1)
        values(120, 200, 1)
        slope(200, H, -1)
    else:
        assert H == 667
        slope(0, 130, 1)
        values(130, 220, 1)
        slope(220, 540, -1)
        values(540, 620, -1)
        slope(620, H, 1)
        left, right = fmpq(220), fmpq(540)
        for _ in range(75):
            t = (left + right) / 2
            d = diff(t)
            assert abs(d) > 0
            if d > 0:
                left = t
            else:
                right = t
        print("equal weights, km", (arb(left) + arb(0, arb(right - left).upper())).str(18))
    print("sign tests passed", H)


def save(panels, path):
    with path.open("x", newline="", encoding="utf8") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(["height_km", "side", *NAMES, "int_h", "int_k", "int_h_moduli", "int_k_moduli"])
        prefix = [arb(0)] * len(NAMES)
        # Keep the two traces of every material interface.
        jumps = {fmpq(t) for t in [150, 2120, 2221, 2291, 2491, 2671, 2876]} | {fmpq(14333, 5)}
        whole = list(map(fmpq, range(2892)))
        for p in panels:
            knots = {t for t in whole if p.left <= t < p.right}
            knots.update(t for t in jumps if p.left <= t <= p.right)
            if p.right == 2891:
                knots.add(p.right)
            for t in sorted(knots):
                z = (t - p.left) / (p.right - p.left)
                vals = p.point(z)
                integ = p.integrate(p.left, t)
                side = "-" if t == p.right else "+" if t in jumps or t == 0 else ""
                row = vals + [prefix[j] + integ[j] for j in [0, 1, 5, 6]]
                assert all(v.rad() < arb("1e-28") for v in row)
                w.writerow([f"{float(arb(t)):.1f}", side, *[f"{float(v):.12e}" for v in row]])
            prefix = [x + y for x, y in zip(prefix, p.integrate(p.left, p.right), strict=True)]


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--second", action="store_true")
    p.add_argument("--csv", type=Path)
    args = p.parse_args()
    tm = Transfer(384, 97, 33) if args.second else Transfer()
    y, panels = tm.solve()
    report(y, panels)
    strict_signs(panels, [730555978, 723974971])
    for H in (391, 667):
        cumulative(panels, H)
    if args.csv is not None:
        save(panels, args.csv)
