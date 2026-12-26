"""Second P1 computation and a comparison with pairing the two stiffnesses.

CC BY 4.0, dainuofei with OpenAI Codex (GPT-6). Uses the same trial files,
chart bounds and moments. Uses all copies and axis-parallel differences.
"""

import json
import sys
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from pathlib import Path

from model import AREA, EG, EM, HERE, JREL, MIN_CURV, SCALE, SIGNS, Input, display, v

UNIT = 1 << 72


def root(q):
    assert q >= 0
    a = isqrt((q.numerator << 144) // q.denominator)
    return F(a, UNIT), F(a + 1, UNIT)


def floor(q):
    return F((q.numerator * UNIT) // q.denominator, UNIT)


def ceil(q):
    return -floor(-q)


def support(S, beta):
    """Infimum of tr(HS), det(H)=1 and H >= beta*I; S may be indefinite."""
    x, y, z = S
    t, r2 = x + z, (x - z) ** 2 + 4 * y * y
    m, d = (beta + 1 / beta) / 2, (1 / beta - beta) / 2
    if t > 0 and r2 * m * m < d * d * t * t:
        l, h = root(t * t - r2)
    else:
        r, R = root(r2)
        l, h = t * m - d * R, t * m - d * r
    return floor(l), ceil(h)


def sides(vs):
    for axis in [0, 1]:
        i, j = next(
            (i, j) for i, j in combinations(range(3), 2) if vs[i][1 - axis] == vs[j][1 - axis]
        )
        yield (i, j) if vs[i][axis] < vs[j][axis] else (j, i)


def gradients(z, x, y, u, v1, abc, area):
    a, b, c = abc
    i, j = x
    k, l = y
    xx, xy, yy = (
        z[i][i] + z[j][j] - 2 * z[i][j],
        z[i][k] - z[i][l] - z[j][k] + z[j][l],
        (z[k][k] + z[l][l] - 2 * z[k][l]),
    )
    xx *= area / (a * c * u * u)
    xy *= area / (a * c * u * v1)
    yy *= area / (a * c * v1 * v1)
    return a * a * xx + 2 * a * b * xy + b * b * yy, a * c * xy + b * c * yy, c * c * yy


def transform(k, g):
    return tuple(g(*p) for p in k)


def reflect(sx, sy, sz, h):
    def action(x, y, z):
        return ((sx * x + h * 200) % 400, sy * y % 200, sz * z % 200)

    return action


def exchange(x, y, z):
    return ((x + 100) % 400, (z + 100) % 200, (y + 100) % 200)


def push(patches, samples, g):
    perm = [v.CENTERS.index(g(*pt)) for pt in v.CENTERS]
    assert sorted(perm) == list(range(16))
    out = {}
    for key, row in samples.items():
        f, (a, b) = patches[key]
        k = transform(key, g)
        p, q = perm[a], perm[b]
        assert patches[k] == (f, (min(p, q), max(p, q)))
        assert k not in out
        out[k] = row if p < q else [-x for x in row]
    return out


def count_errors(patches, samples):
    # Use sorted physical endpoints. No oriented_links or branch names.
    pairs = defaultdict(list)
    for key, row in samples.items():
        a, b = patches[key][1]
        for i, j, ray in [
            (0, 1, row[::21]),
            (0, 2, row[:21]),
            (1, 3, row[-21:]),
            (2, 3, row[20::21]),
        ]:
            edge = tuple(sorted((key[i], key[j])))
            pairs[edge].append((a, b, ray if key[i] < key[j] else ray[::-1]))
    assert len(pairs) == 368
    failures = 0
    for terms in pairs.values():
        if len(terms) == 2:
            assert terms[0][:2] == terms[1][:2]
            failures += sum(x != y for x, y in zip(terms[0][2], terms[1][2], strict=True))
        else:
            (a, b, x), (i, c, y), (j, k, z) = sorted(terms)
            assert a == i and j == b and k == c
            failures += sum(p + r != q for p, q, r in zip(x, y, z, strict=True))
    return failures


def check_flux(patches, samples, p):
    # Make each of the 3*441 true nodal integrals a separate indeterminate.
    sums = [[[0] * 441 for c in range(16)] for f in range(3)]
    for key, row in samples.items():
        f, (a, b) = patches[key]
        for j, val in enumerate(row):
            sums[f][a][j] += val
            sums[f][b][j] -= val
    for block in sums:
        for col in zip(*block, strict=True):
            assert all(x == col[6] * w for x, w in zip(col, p, strict=True))


def direct_lift(patches, samples, sig):
    out = {}
    for a, b, c, h in product((1, -1), (1, -1), (1, -1), (0, 1)):
        s = (-1) ** h
        for d, t in zip((a, b, c), sig):
            s *= t if d < 0 else 1
        for key, values in push(patches, samples, reflect(a, b, c, h)).items():
            row = [s * x for x in values]
            assert out.setdefault(key, row) == row
    assert out.keys() == patches.keys()
    return out


class Trial:
    def __init__(self, src, sig, data):
        patches = src.topo[0]
        self.sig = sig
        samples = {tuple(map(tuple, k)): row for k, row in data}
        assert len(samples) == len(data) == 18
        assert all(
            len(row) == 441 and all(type(x) is int for x in row) for row in samples.values()
        )
        self.lift = direct_lift(patches, samples, sig)
        p = [0] * 16
        if sig == (1, 1, -1):
            p[6] = p[15] = 1
            p[7] = p[14] = -1
        self.w = {k: p[a] - p[b] for k, (_, (a, b)) in patches.items()}
        partner = (-sig[0], sig[2], sig[1])
        for base in (self.lift, {k: [x] * 441 for k, x in self.w.items()}):
            check_flux(patches, base, p)
            image = push(patches, base, exchange)
            assert push(patches, image, exchange) == {
                k: [-z for z in row] for k, row in base.items()
            }
            for u, ss in ((base, sig), (image, partner)):
                assert count_errors(patches, u) == 0
                for i, s in enumerate((*ss, -1)):
                    g = [-1 if j == i else 1 for j in range(3)]
                    assert push(patches, u, reflect(*g, int(i == 3))) == {
                        k: [s * t for t in row] for k, row in u.items()
                    }
        print(
            "Direct lift",
            v.label(sig),
            "to",
            v.label(partner),
            "all seam and triple conditions, flux polynomials, exchange squared = -I",
        )


def direct_boundary(src, field, rad):
    """Bound each copy separately, using the common oriented-link data."""
    table = {(s, i): [[F(h, 2**42) for h in row] for row in m] for s, i, m, _ in src.rows}
    value = F(0)
    patches, links = src.topo[:2]
    for (key, q), (_, rev) in links.items():
        name = v.TRACE[patches[key][0]][q]
        if not name or name == "8":
            continue
        assert rev == name.startswith("-")
        z = field.lift[key]
        ray = (z[::21], z[:21], z[-21:], z[20::21])[q]
        if rev:
            ray = ray[::-1]
        w = abs(field.w[key]) * rad
        for j in range(20):
            a, b = (F(h, SCALE) for h in ray[j : j + 2])
            m, t = (a + b) / 2, (a - b) / 2
            if j == 19:
                t = -t
            g = table[name.lstrip("-"), j]
            value += sum(
                max(x * r for x in bounds) for bounds, r in zip(g, (m * m, 2 * m * t, t * t))
            )
            value += 2 * w * (max(map(abs, g[0])) * abs(m) + max(map(abs, g[1])) * abs(t))
            value += w * w * max(0, g[0][1])
            value += (g[6][1] - g[0][0]) * (max(abs(a), abs(b)) + w) ** 2
    return value


class Audit:
    def __init__(self, src, field):
        self.field = field
        self.groups = [
            [k for k, (kind, pair) in src.topo[0].items() if kind == f] for f in range(3)
        ]
        self.nodes = [list(zip(*(field.lift[k] for k in group))) for group in self.groups]
        self.weights = [[field.w[k] for k in group] for group in self.groups]
        self.energy = self.mass = self.flux = F(0)
        self.short = [F(0)] * 3
        self.mins, self.lo, self.hi = [[F(0)] * 3 for _ in range(3)]
        for f, vals in enumerate(self.nodes):
            w = self.weights[f]
            self.mins[f] = min(F(sum(a * a for a in row), SCALE**2) for row in vals)
            signs = [F(sum(a * b for a, b in zip(w, row)), SCALE) for row in vals]
            self.lo[f], self.hi[f] = min(signs), max(signs)

    def triangle(self, f, vs, area, j0):
        vals = [self.nodes[f][i * 21 + j] for i, j in vs]
        z = [[F(sum(x * y for x, y in zip(a, b)), SCALE**2) for b in vals] for a in vals]
        # Exact mass at the three edge midpoints. Retain J_-, distribute
        # the residual area freely subject only to its total on each chart.
        mass = sum(z[i][i] + 2 * z[i][j] + z[j][j] for i, j in combinations(range(3), 2)) / 12
        s = sum(a * b for row in vals for a, b in zip(row, self.weights[f]))
        self.mass += area * j0 * mass
        self.short[f] += area * j0
        self.flux += area * j0 * F(s, 3 * SCALE)
        self.mins[f] = min(self.mins[f], min(map(min, z)))
        return z

    def finish(self, src):
        cl, ch, ww = self.flux, self.flux, F(0)
        for f in range(3):
            a, b = (end - self.short[f] for end in AREA[f])
            assert a > 0 and self.mins[f] >= 0
            self.mass += a * self.mins[f]
            cl += min(a * self.lo[f], b * self.lo[f])
            ch += max(a * self.hi[f], b * self.hi[f])
            ww += sum(x * x for x in self.weights[f]) * AREA[f][0]
        # Reversibly pass through reference geometry, using the full comparison
        # |Q_* - Q_0| <= EG*E_0 + EM*M_0 rather than a separate edge charge.
        err = JREL * sum(max(-a, b) * z[1] for a, b, z in zip(self.lo, self.hi, AREA))
        rad = (max(-cl, ch) + err) / ((1 - JREL) * ww) if ww else F(0)
        assert ww or cl == ch == err == 0
        mass = (1 - JREL) * self.mass - rad * (max(-cl, ch) + err)
        mu = sum(
            max(0, x - F(".0000001")) * max(0, m - 2 * rad * max(-a, b))
            for x, m, a, b in zip(MIN_CURV, self.mins, self.lo, self.hi)
        )
        edge = direct_boundary(src, self.field, rad)
        num = (1 + EG) * self.energy + edge - mu
        assert min(num, mass) > 0
        upper = num / mass + EM / (1 - JREL)
        print(
            "All copies",
            v.label(self.field.sig),
            "E, mass lower, |correction|, Robin upper, reference curvature lower, quotient",
            display(self.energy, mass, rad, edge, mu, upper),
        )
        return upper


def main(root):
    src = Input(root)
    src.verify(root)
    data = json.loads((HERE / "fields.json").read_text())
    A, B = [Audit(src, Trial(src, sig, data[v.label(sig)])) for sig in SIGNS]
    ts = list(map(F, src.d["knots"]))
    separate_lo = separate_hi = joint_lo = joint_hi = F(0)
    for (f, i, j), (_, lo, hi, metrics) in src.d["cells"]:
        for vs, (abc, ell, j0, j1) in zip(v.triangles(i, j), metrics, strict=True):
            x, y = sides(vs)
            u = ts[i + 1] - ts[i]
            w = ts[j + 1] - ts[j]
            area = u * w / 2
            coeffs = a, _, c = tuple(map(F, abc))
            beta = a * c * F(ell)
            ss = []
            for case in (A, B):
                gram = case.triangle(f, vs, area, F(j0))
                S = gradients(gram, x, y, u, w, coeffs, area)
                case.energy -= support(tuple(-v for v in S), beta)[0]
                ss.append(S)
            l, h = support(tuple(-v for v in ss[0]), beta)
            ll, hh = support(ss[1], beta)
            p, q = support(tuple(b - a for a, b in zip(*ss)), beta)
            separate_lo += l + ll
            separate_hi += h + hh
            joint_lo += p
            joint_hi += q
    print(
        "Min (E_B-E_A), separate and joint, gain",
        display(
            separate_lo,
            separate_hi,
            joint_lo,
            joint_hi,
            joint_lo - separate_hi,
            joint_hi - separate_lo,
        ),
    )
    assert F(".0002241") < joint_lo - separate_hi <= joint_hi - separate_lo < F(".0002242")
    left, right = A.finish(src), B.finish(src)
    assert F("1.108834") < left < F("1.108835") and right < F("1.321562")
    print("PASS: direct trial checks and joint stiffness comparison")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
