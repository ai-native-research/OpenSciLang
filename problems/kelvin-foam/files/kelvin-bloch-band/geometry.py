"""Integral certificates for the three boundary branches and global constants.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
Run after arcs.py. See the accompanying record for assumptions and attribution.
No source data are included. All integrals use outward rounding.
"""

import bisect
import gzip
import json
import sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import flint
from arcs import B_HASH, CURVE, LENGTHS, SUR, ar, ceil_ball, floor_ball, read_pin
from flint import arb as R
from tips import TOP
from tips import verify as verify_tips

if not __debug__:
    raise SystemExit("run without -O")
flint.ctx.prec = 224
flint.ctx.threads = 1
BULK = "research_v2/cert/c1_bulk_cert.json"
BITS = 42
NAMES = {"12": ["12", "flat12"], "24": ["24", "flat24"], "48": ["a", "b", "2"]}
TAIL = F(1, 2**52)
WIDTH = F(3, 500)


def bounds(x):
    return [floor_ball(x, BITS) - 2, ceil_ball(x, BITS) + 2]


def ball(lo, hi):
    lo, hi = F(lo), F(hi)
    assert lo <= hi
    return ar(F(lo)).union(ar(F(hi)))


def unpack(pair):
    lo, hi = pair
    return ball(lo, hi) / 2**BITS


def endpoint(name, i):
    return i == 19 or i == 0 and "12" not in name


DIGESTS = {
    "48": "40f0c4f3505ce500d9c8a6b53d415c9d399bcbf716a1970c448a95d91ea45103",
    "24": "e1a576018d295691893c9c1c3386bcb10b31383ac3ed7957e80fe4e871047de8",
    "12": "4f7e3e4c2310adbf6d7a7a0ca4aa57beac79327c7d8ad170aedac60d09d56e67",
}


def segments(pieces, family):
    path = pieces / (family + ".jsonl")
    if pieces.resolve() == Path(__file__).resolve().parent:
        with gzip.open(path.with_suffix(".jsonl.gz"), "rb") as stream:
            data = stream.read(4_000_001)
        assert len(data) <= 4_000_000 and sha256(data).hexdigest() == DIGESTS[family]
        return data.splitlines()
    return path.read_bytes().splitlines()


def collect(pieces, d, curve, *, coarse=False):
    assert TOP == F(".0043") and TAIL == F(1, 1 << 52)
    top = TOP
    if coarse:
        # Alternative terminal bound from the arclength comparison.
        top = F(".02")
        assert top**25 * (WIDTH / 4) ** 9 > (F(".27") * WIDTH) ** 25
    nodes = list(map(F, d["knots"]))
    assert nodes[1] == 1 - nodes[-2] == WIDTH
    rows = []
    for k, names in NAMES.items():
        # One lower step function per receiving edge. On the tips use x from
        # the vertex; elsewhere x increases with the common parameter.
        knots = [F(v[0]) * F(2) ** v[1] for v in curve["tables"][k]]
        assert knots[0] == 0 and knots[-1] == 1
        parts = {s: [[R(0) for _ in range(7)] for i in range(20)] for s in names}
        costs = {s: [R(0) for i in range(20)] for s in names}
        left = F(0)
        count = tails = 0
        for line in segments(pieces, k):
            u, v, data, speed = json.loads(line)
            u, v = F(u), F(v)
            assert left == u < v <= 1 and v <= knots[bisect.bisect_right(knots, u)]
            left = v
            i = bisect.bisect_right(nodes, u) - 1
            a, b = nodes[i : i + 2]
            assert a <= u < v <= b
            dx = b - a
            x, y = (u - a) / dx, (v - a) / dx
            if i == 19:
                x, y = 1 - y, 1 - x
            term = endpoint(k, i)
            tiny = term and x == 0
            if tiny:
                assert dx == WIDTH and not data and v - u == TAIL and speed == 0
                tails += 1
            else:
                assert 1 << 38 < speed <= 1 << 40 and set(data) == set(names)
                assert (
                    sum(
                        data[n][0] for n in (names if k == "48" else [k, k, "flat" + k])
                    )
                    <= 0
                )
                assert (
                    sum(
                        data[n][1] for n in (names if k == "48" else [k, k, "flat" + k])
                    )
                    >= 0
                )
                count += 1
            X, Y = ar(x), ar(y)
            for name in names:
                vec = parts[name][i]
                if not tiny:
                    l, h = data[name]
                    assert l <= h
                    lower, upper = ar(dx) * l / (1 << 40), ar(dx) * h / (1 << 40)
                    cost = (-lower).max(R(0)) * (Y.sqrt() if term else 1)
                    vec[6] += upper * (Y - X)
                else:
                    # top x^(-9/25) <= top y^(7/50) x^(-1/2) on (0,y).
                    cost = ar(top) * Y ** (R(7) / 50)
                costs[name][i] = costs[name][i].max(cost)
                for p in [1, 2]:
                    if tiny:
                        val = [
                            (-ar(top)) ** p
                            * Y ** (R(25 * j - 9 * p) / 25)
                            * 25
                            / (25 * j - 9 * p)
                            for j in (1, 2, 3)
                        ]
                        if p == 1:
                            vec[6] -= val[0]
                    else:
                        val = [lower**p * (Y**j - X**j) / j for j in (1, 2, 3)]
                    r, s, t = val
                    for j, z in enumerate([r, r - 2 * s, r - 4 * s + 4 * t]):
                        vec[3 * p - 3 + j] += z
        assert left == 1 and tails == (1 if k == "12" else 2)
        print("Integrated", k, count, "pieces plus", tails, "power tails")
        for name in names:
            for i, vec in enumerate(parts[name]):
                rows.append(
                    [
                        name,
                        i,
                        [bounds(x) for x in vec],
                        ceil_ball(costs[name][i], BITS) + 2,
                    ]
                )
    assert len(rows) == 140
    return rows


def pack_verify(reference, actual):
    assert len(actual) == len(reference)
    for (n, i, m, r), (n2, i2, m2, r2) in zip(reference, actual, strict=True):
        assert (n, i) == (n2, i2) and r >= r2 - 1
        # Each fresh interval already includes two guard ulps.
        assert all(
            a <= c + 1 <= d - 1 <= b for (a, b), (c, d) in zip(m, m2, strict=True)
        )


def pins(d, root):
    def get(key):
        return json.loads(read_pin(root / key, d["pins"][key]), parse_float=F)

    return get(CURVE), get(BULK), get(SUR)


def input_bounds(d, root, rows, *, by_type=False):
    """Cross-check sign, bulk budget, fourth moments and cap transfer."""
    c, b, s = pins(d, root)
    assert flint.ctx.prec == 224
    zero = R(0)
    pi = R.pi()
    r = R("4.502612e-8")
    e = 2 * r
    j = R(".000002062")
    sym = lambda x: (-x).union(x)
    p0 = sum(F.from_float(float.fromhex(v)) for v in s["jet_qd4_hex"][5])
    p = ar(p0) + sym(r)
    assert R(".166201") < p < R(".166203")
    # The wider printed intervals of Jeong v2 Prop. 2.3, p.10.
    # The pinned C1.3 data must agree, but none of their extra digits
    # are used in the area or angular estimates.
    areas0 = []
    for key, t, lo, hi in [
        ("A1", 1, ".43801317402927", ".43801317403525"),
        ("A2", 1, ".30522875295197", ".30522875296525"),
        ("A3_quarter", 4, ".1381479051899790", ".1381479051899791"),
    ]:
        assert R(lo) < ball(*b["combined"][key]) < R(hi)
        areas0.append(ball(lo, hi) * t)
    areas = [(1 + sym(j)) * v for v in areas0]
    assert all(x < R(hi) for x, hi in zip(areas, [".438015", ".305231", ".552594"]))
    assert all(x > R(lo) for x, lo in zip(areas, [".438011", ".305227", ".552589"]))
    S = 24 * (areas[0] + areas[1]) + 6 * areas[2]
    # Intersect with the independent perimeter enclosure of Prop. 2.3.
    S = S.intersection(ball("21.15335051", "21.15336143"))
    assert R("7.05111") < S / 3 < R("7.05113")
    # The default comparison uses only the .23 bound of v2 (both types).
    # The historical comparison also checks the per-type C1.3 figures.
    if by_type:
        for f, h in zip(["F1", "F2"], [".1481", ".2242"]):
            assert b["faces"][f]["upper"]["d^.36_Hess"] < F(h)
    # Recompute the coefficient-only L2 bounds in Prop. 3.4.
    D = R(".14")
    z = R("1.02")
    t2 = (R(13) / 7 + 1) / R(".98")
    H = (
        R(".23")
        * (R(".45") * D ** (-R(36) / 25) + 10 * D ** (R(14) / 25) * 25 / 14)
        .sqrt()
        .sqrt()
    )
    T = (
        R(".23")
        * (3 * D ** (-R(18) / 25) + R("10.5") * D ** (R(7) / 25) * 25 / 7).sqrt()
    )
    q = 1 / (1 - e)
    dA = q**2 * (R(".354") * (1 + t2)).sqrt() * r + 3 * q**3 * e * H
    dk = q**2 * t2.sqrt() * r + 5 * q**3 * e * T
    lb = z * ((1 + e) ** 2 * dA * (2 * H + dA) + (2 * e + e**2) * H**2)
    le = z * R(8).sqrt() * ((1 + e) * dk + e * T)
    assert lb < R("2e-7") and le < R("2.4e-6")
    # Jeong pp.14-17. Include the radial map of the planar hexagon.
    D0 = (R("2.8") + 2 * R(".66")) * r / R(".18")
    gd = 2 * D0 / (1 - D0)
    assert 2 * D0 + D0**2 < j and gd < j
    a0, b0 = 2 / R(".18"), R(".66") / R(".18")
    B4 = R(".354") * (a0 / 144 + (1 + b0) / 12)
    B6 = R(".354") * B4 * (a0 / 12 + 3 * (1 + b0))
    loss = lb * B4 + le * (a0 * B4**2 + 4 * b0 * B6).sqrt()
    eg, em = gd + z * loss, 144 * loss
    assert eg < R(".000010624") and em < R(".001209")
    assert (R(".388496") - eg) / (1 + gd) > R(".38848")
    assert (R("180.269") + em) / (1 - j) < R("180.271")
    print(
        "Material Lb, Le, gradient, mass upper x 10^13",
        *(ceil_ball(t * 10**13, 0) for t in (lb, le, eg, em)),
    )
    qs = {s: zero for a in NAMES.values() for s in a}
    qpos = dict.fromkeys(qs, zero)
    received = set()
    for name, i, m, cost in rows:
        assert name in qs and 0 <= i < 20 and (name, i) not in received
        received.add((name, i))
        assert len(m) == 7 and m[6][1] >= m[0][0] and cost > 0
        qs[name] += unpack([m[0][0], m[6][1]])
        lower = R(m[0][0]) / (1 << BITS)
        upper = R(m[6][1]) / (1 << BITS)
        # q^+ = q + q^- and the lower function dominates q^- after
        # taking a negative part. Bound its L1 norm by its L2 norm.
        qpos[name] += upper + (unpack(m[3]).sqrt() - lower) / 2
    assert len(received) == 140
    # Six face corners at each tetrahedral vertex. The geodesic curvatures
    # cancel exactly along every Plateau line on the true equilibrium.
    ext = (R(1) / 3).acos()
    cs = [2 * pi - n * ext for n in (5, 5, 6)]
    H2 = p**2 * areas[0]
    total = 24 * H2 - 2 * (108 * pi - 276 * ext)
    assert R("1.195967272") < total < R("1.195968785")
    # Use only the wider, velocity-derived bounds printed by arcs.py.
    for key, (lo, hi) in LENGTHS.items():
        assert R(lo) < ball(*c["branches"][key]["length"]) < R(hi)
    l12, l48 = [ball(*LENGTHS[key]) * (1 + sym(e)) for key in ("12", "48")]
    pressure = [p * v / R(3).sqrt() for v in (-(4 * l48 + l12), 4 * l48, 4 * l12)]
    I0 = [
        2 * (qs["a"] + qs["b"] + qs["12"]),
        2 * (qs["2"] + qs["24"]),
        4 * (qs["flat12"] + qs["flat24"]),
    ]
    positive = [
        2 * (qpos["a"] + qpos["b"] + qpos["12"]),
        2 * (qpos["2"] + qpos["24"]),
        4 * (qpos["flat12"] + qpos["flat24"]),
    ]
    ceilings = (".127", ".332", ".0065")
    assert all(x + 2 * le < R(y) for x, y in zip(positive, ceilings))
    print("True face Robin positive part below", *ceilings)
    # L2 bound per receiving face, perimeter < 4. No identity is imposed on
    # the nonstationary welded reference.
    mu = [
        2 * (x + sym(2 * le) - y - c0) + t
        for x, y, c0, t in zip(I0, pressure, cs, [H2, zero, zero])
    ]
    assert I0[0] + 2 * le < R("-.1099")
    assert mu[2].contains(0) and (24 * (mu[0] + mu[1])).overlaps(total)
    assert 2 * (-I0[2] + sym(2 * le) - pressure[2] - cs[2]) > 3

    def show(x):
        return (
            "["
            + str(floor_ball(10**9 * x, 0))
            + ","
            + str(ceil_ball(10**9 * x, 0))
            + "]*1e-9"
        )

    print("Sum of squared curvature:", show(total))
    print("Robin integrals (welded):", *(show(x) for x in I0))
    print("Face budgets (true):", *(show(x) for x in mu))
    out = []
    for i in [0, 1]:
        # Full-face budget halves by reflection. A coarse interval
        # constraint mu_i >= 0 suffices for the cross-check.
        ma = mu[i].intersection(total / 24 - mu[1 - i]).intersection(ball(0, ".05"))
        out.append(F(ceil_ball((ma + lb) / 2, 24), 1 << 24))
    assert out[0] < F(".009461") and out[1] < F(".015820")
    out.append(F(0))
    print("Welded half-patch upper bounds:", *map(float, out))
    return tuple(out)


def encode(rows):
    lines = (json.dumps(row, separators=(",", ":")) for row in rows)
    return ("[\n" + ",\n".join(lines) + "\n]\n").encode("utf-8")


def main():
    root, cert, folder, file = map(Path, sys.argv[1:])
    d = json.loads(read_pin(cert, B_HASH))
    verify_tips(root, d)
    rows = collect(folder, d, pins(d, root)[0])
    input_bounds(d, root, rows)
    if file.exists():
        pack_verify(json.loads(file.read_text()), rows)
        print("PASS: published integral enclosures")
    else:
        file.write_bytes(encode(rows))
        print("Wrote", file)


if __name__ == "__main__":
    main()
