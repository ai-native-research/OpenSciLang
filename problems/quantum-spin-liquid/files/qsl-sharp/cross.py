"""Check examples independently by bit swaps. Also test exact binary64 weights.
dainuofei, CC BY 4.0. Run python3 cross.py or python3 cross.py --export.
"""

import csv
import sys
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator, eigsh, minres

ROOT = Path(__file__).resolve().parent
DATA = ROOT.parent / "qsl-ed-2x2-4x4-open" / "bonds_4x4.csv"
TOL = Q(1, 10**8)
TINY = Q(1, 10**39)
FINE = 10**44
SHORT = 20 * (1 << 40)
SHRINK = Q(9999, 10000)


def check(ok, where):
    if not ok:
        raise ArithmeticError(where)


def load():
    target = {}
    with DATA.open(newline="", encoding="utf-8") as stream:
        for r in csv.DictReader(stream):
            key = (20 * Q(r["g"]), int(r["i"]), int(r["j"]))
            check(key not in target, "repeat")
            target[key] = Q(r["SiSj"])
    bonds = sorted((i, j) for g, i, j in target if g == 0)
    edge = []
    for i, j in bonds:
        dx, dy = abs(i % 4 - j % 4), abs(i // 4 - j // 4)
        check(0 <= i < j < 16 and max(dx, dy) == 1, "coordinates")
        edge.append(dx + dy == 1)
    check(len(edge) == 42 and sum(edge) == 24 and len(target) == 126, "input")
    offsets = {}
    with (ROOT / "models.csv").open(newline="", encoding="utf-8") as stream:
        for r in csv.DictReader(stream):
            g, s, t, i, j, value, _sign = map(int, r.values())
            check((i, j) == bonds[t] and (g, s, i, j) not in offsets, "order")
            offsets[g, s, i, j] = value
    check(len(offsets) == 252, "examples")
    return bonds, edge, target, offsets


def swaps(bonds):
    # Basis sorted by unsigned bit pattern. Each permutation is stored in full.
    states = [m for m in range(65536) if m.bit_count() == 8]
    index = {m: h for h, m in enumerate(states)}
    perms = []
    for i, j in bonds:
        mask = (1 << i) | (1 << j)
        row = [index[m ^ mask] if (m & mask) not in (0, mask) else index[m] for m in states]
        check(all(row[x] == h for h, x in enumerate(row)), "involution")
        perms.append(row)
    check(len(states) == 12870, "dimension")
    return perms


def rounded(offsets, scale):
    target = [Q(x * SHORT, FINE) * scale for x in offsets]
    points = [q // 1 for q in target]
    count = -sum(points)
    check(0 <= count < len(points), "remainder")
    for i in sorted(range(len(points)), key=lambda i: points[i] - target[i])[:count]:
        points[i] += 1
    check(sum(points) == 0 and max(abs(x - y) for x, y in zip(points, target)) < 1, "rounding")
    return points


def verify(perms, g, weights, delta, D, values):
    """K = 4D H. Get trials by MINRES, check integer residual against the inherited cut."""
    check(sum(delta) == 0 and sum(weights) == (24 * 20 + 18 * g) * (D // 20), "scale")
    n = len(perms[0])
    h = coo_matrix(
        (
            np.repeat(np.asarray(weights, float) / (2 * D), n),
            (np.tile(np.arange(n), len(perms)), np.asarray(perms).ravel()),
        ),
        shape=(n, n),
    ).tocsr()
    h.setdiag(h.diagonal() - sum(weights) / (4 * D))
    _, u = eigsh(h, k=1, which="SA", tol=1e-14, v0=np.sin(np.arange(n)))
    v = [round(float(x) * 10**50) for x in u[:, 0]]
    cut = Q(-71 if g else -89, 10) - Q(sum(map(abs, delta)), 2 * D)
    for _ in range(6):
        kv = [-sum(weights) * x for x in v]
        for w, p in zip(weights, perms, strict=True):
            kv = [x + 2 * w * v[r] for x, r in zip(kv, p, strict=True)]
        norm = sum(x * x for x in v)
        energy = sum(x * y for x, y in zip(v, kv, strict=True))
        rho = Q(energy, 4 * D * norm)
        raw = [energy * x - norm * y for x, y in zip(v, kv, strict=True)]
        check(rho < cut, "cut")
        if sum(x * x for x in raw) < (4 * D * norm * TINY * (cut - rho)) ** 2 * norm:
            break
        v0 = np.array(v, float) / isqrt(norm)
        e = float(rho)

        def mat(x, e=e, v0=v0):
            return h @ x - e * x + v0 * (v0 @ x)

        rhs = np.array(raw, float) / (4 * D * norm)
        mag = np.linalg.norm(rhs)
        dv, status = minres(
            LinearOperator(h.shape, mat, dtype=float),
            rhs / mag,
            rtol=1e-14,
        )
        check(status == 0, "linear solve")
        v = [x + round(float(y)) for x, y in zip(v, dv * mag, strict=True)]
    else:
        raise ArithmeticError("state")
    err = []
    for row, target in zip(perms, values, strict=True):
        corr = sum(x * v[j] for x, j in zip(v, row, strict=True))
        err.append(abs(Q(2 * corr - norm, 4 * norm) - target))
    check(all(abs(x - TOL) > TINY for x in err), "boundary unresolved")
    return sum(x > TOL for x in err), TOL - max(err) - TINY


def main():
    bonds, edge, target, offsets = load()
    export = sys.argv[1:] == ["--export"]
    check(export or len(sys.argv) == 1, "usage")
    if export:
        out = csv.writer(sys.stdout, lineterminator="\n")
        out.writerow(["20g", "i", "j", "integer_coefficient"])
    else:
        perms = swaps(bonds)
        with (ROOT / "portable.csv").open(newline="", encoding="utf-8") as src:
            rows = [tuple(map(int, r.values())) for r in csv.DictReader(src)]
        check(len(rows) == 126, "length")
    for group, g in enumerate((0, 10, 11)):
        values = [target[g, i, j] for i, j in bonds]
        base = [20 if b else g for b in edge]
        for s in (1, -1):
            delta = [offsets[g, s, i, j] for i, j in bonds]
            if export:
                if s > 0:
                    for (i, j), b, v in zip(bonds, base, rounded(delta, SHRINK), strict=True):
                        out.writerow([g, i, j, b * (SHORT // 20) + v])
                continue
            full = [b * (FINE // 20) + x for b, x in zip(base, delta)]
            bad, margin = verify(perms, g, full, delta, FINE, values)
            check(not bad and margin > Q("9e-35"), "fine")
            print("20g", g, "sign", s, "margin * 1e38 >=", margin * 10**38 // 1)
            if s != 1:
                continue
            for factor in (Q(1), SHRINK):
                small = rounded(delta, factor)
                ints = [b * (SHORT // 20) + x for b, x in zip(base, small)]
                check(max(map(abs, ints)) < 2**53, "binary64")
                bad, margin = verify(perms, g, ints, small, SHORT, values)
                if factor == 1:
                    check(bad > 0, "control")
                    print("  rounded without shrinking, outside count", bad)
                else:
                    check(
                        rows[42 * group : 42 * (group + 1)]
                        == [(g, i, j, t) for (i, j), t in zip(bonds, ints, strict=True)],
                        "table",
                    )
                    check(not bad and margin > 0, "portable")
                    i = bonds.index((0, 1) if g else (1, 2))
                    # Positive maximum <= rational anchor + 3e-30, checked in solve.py.
                    ratio = Q(small[i], SHORT) / (Q(delta[i], FINE) + Q("3e-30"))
                    check(ratio > Q("0.99989"), "fraction")
                    print(
                        "  portable, outside count",
                        bad,
                        "margin * 1e15 >=",
                        margin * 10**15 // 1,
                        "fraction in ppm >=",
                        ratio * 10**6 // 1,
                    )


if __name__ == "__main__":
    main()
