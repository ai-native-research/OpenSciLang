"""Cross-check the two extended pencils by substitution and a second inertia test.

This is an internal audit, not an independent replication of the geometry.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import json
import sys
from collections import defaultdict
from fractions import Fraction as F
from itertools import pairwise, product
from math import isqrt
from pathlib import Path

import audit_upper as alt
import lower
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from estimates import ETA, GAMMA, LAMBDA, PENALTY, THETA, Estimates, H, mesh
from fields import Field, expand, seams
from model import AREA, DELTA, EPS, HERE, SCALE, SIGNS, Input, display, v


def alternate(src, field, estimate, lam):
    """Use the two perpendicular edges instead of rotating three sides."""
    knots = list(map(F, src.d["knots"]))
    info = alt.Audit(src, field)
    edges = dict(src.ref[2])
    for q, (a, b) in enumerate(
        [((0, 0), (1, 0)), ((0, 0), (0, 1)), ((20, 0), (0, 1)), ((0, 20), (1, 0))]
    ):
        line = [(a[0] + i * b[0], a[1] + i * b[1]) for i in range(21)]
        for i, ends in enumerate(pairwise(line)):
            edges[ends] = 1160 + 20 * q + i
    assert sorted(edges.values()) == list(range(1240))
    cr = [tuple(i * 21 + j for i, j in e) for e in sorted(edges, key=edges.get)]
    grad = [defaultdict(F) for _ in range(3)]
    cap = [defaultdict(F) for _ in range(3)]
    aux = iter(src.d["local_bounds"])
    center = [
        F(sum(x * x for member in rays for x in member), 441 * SCALE**2) for rays in info.nodes
    ]
    mass, worst = [F(0)] * 3, [F(0)] * 3
    prices = [[] for _ in range(3)]
    gain_lo = gain_hi = F(0)
    for (f, i, j), (_, lo, hi, data) in src.d["cells"]:
        u, w = knots[i + 1] - knots[i], knots[j + 1] - knots[j]
        area = u * w / 2
        for vs, (abc, ell, l, r) in zip(v.triangles(i, j), data, strict=True):
            abc = a, b, c = tuple(map(F, abc))
            ell, l, r = map(F, (ell, l, r))
            beta = ell * a * c
            x, y = alt.sides(vs)
            U = [2 * (int(t == x[0]) - int(t == x[1])) / u for t in range(3)]
            V = [2 * (int(t == y[0]) - int(t == y[1])) / w for t in range(3)]
            ids = [edges[tuple(sorted(vs[:t] + vs[t + 1 :]))] for t in range(3)]
            for h, k in product(range(3), repeat=2):
                if ids[h] >= ids[k]:
                    p = (a * U[h] + b * V[h]) * (a * U[k] + b * V[k]) + c * c * V[h] * V[k]
                    grad[f][ids[h], ids[k]] += ell * area * p
            d = F(next(aux)[1])
            if f == 2 or (i, j) in v.TIPS[f]:
                d = F(0)
            else:
                d -= sum(row[3] for row, t in zip(src.caps[f], lo) if F(t) <= F(".085"))
            cap_k = area * r * d
            for t in ids:
                cap[f][t] += cap_k / 3
            gram = info.triangle(f, vs, area, l)
            g = alt.gradients(gram, x, y, u, w, abc, area)
            a1, a2 = alt.support(g, beta)
            ratio = GAMMA * THETA / (GAMMA + THETA * (1 / beta**2 - 1))
            gain_lo += alt.floor(ratio * (a1 - beta * (g[0] + g[2])))
            gain_hi += alt.ceil(ratio * (a2 - beta * (g[0] + g[2])))
            worst[f] = max(worst[f], 1 - l / r)
            values = [gram[s][t] for s, t in product(range(3), repeat=2) if s <= t]
            mass[f] += (
                area
                * (
                    r * sum(values)
                    - sum(max((z - center[f]) * l, (z - center[f]) * r) for z in values)
                )
                / 6
            )
            prices[f].append((max(values), cap_k))
    assert next(aux, None) is None
    assert gain_lo - F("2e-16") < estimate.gain_g < gain_hi + F("2e-16")
    gain_m = dual = F(0)
    for f in range(3):
        gain_m += lam * ETA / (ETA + lam * worst[f]) * max(0, mass[f] - center[f] * AREA[f][1])
        # Dual upper bound: minimize mu*s + sum cap*(value-s)_+.
        if f != 2:
            available = F(0)
            for cut, limit in sorted(prices[f], reverse=True):
                available += limit
                if available >= src.mu[f]:
                    break
            assert available >= src.mu[f]
            dual += src.mu[f] * cut + sum(c * max(0, z - cut) for z, c in prices[f])
    assert dual == estimate.bulk and gain_m == estimate.gain_m
    return grad, cap, cr


def add(target, mat, columns, mult):
    # Work in polynomial coefficients. A cross term is stored twice a
    # symmetric-matrix entry. No ordered-pair filtering during substitution.
    for (i, j), x in mat.items():
        val = mult * (1 if i == j else 2) * x
        for a, u in columns[i]:
            for b, w in columns[j]:
                target[max(a, b), min(a, b)] += val * u * w


def independent(src, field, est, stencil):
    n, pp, reps, coords = field.space
    off = n + len(pp)
    z = off + 12
    case = SIGNS.index(field.sig)
    original, cost = [], []
    for f in range(3):
        m = defaultdict(F, src.local[0][f])
        h = defaultdict(F, {ij: -GAMMA * g for ij, g in stencil[0][f].items()})
        for j, mass in src.local[1][f].items():
            m[j, j] -= LAMBDA[case] * mass
            d = stencil[1][f][j]
            h[j, j] -= ETA * mass + H * (1 + EPS) * d / DELTA
            if f < 2:
                h[1240, j] = H * d
        if pp:
            m[1240, 1240] -= src.local[2][f][0] / PENALTY[case]
        if f < 2:
            h[1240, 1240] = H * m[1241, 1241]
        original.append(m)
        cost.append(h)

    patches, links = src.topo[:2]
    poly = defaultdict(F)
    poly[z, z] += est.gain_g + est.gain_m - H / (1 + H) * (1 + EPS) * est.bulk
    for key, mult in reps:
        f, pair = patches[key]
        t = [F(field.lift[key][a] + field.lift[key][b], 2 * SCALE) for a, b in stencil[2]]
        cols = [[(a + j, s) for a, s in coords[key, pair]] for j in range(1160)]
        for q in range(4):
            e, flip = links[key, q]
            ray = [[(a + j, s) for a, s in coords[e, pair]] for j in range(20)]
            cols.extend(ray[::-1] if flip else ray)
        diff = [row + [(z, -h)] for row, h in zip(cols, t)]
        cols.append([(n, field.w[key])] if pp else [])
        if f < 2:
            # Introduce TWO auxiliary variables r0 and r1, one for v
            # and one for v-yT. They attain their optima simultaneously at
            # r0=r/(1+h), r1=r0-omega*w*y, with r=(1+h)*omega*(d.v).
            omega = -1 / original[f][1241, 1241]
            d = stencil[1][f]
            w = sum(d[i] * x for i, x in enumerate(t))
            s = (1 + EPS) / DELTA * sum(d[i] * x * x for i, x in enumerate(t)) - omega * w * w
            poly[z, z] += mult * H / (1 + H) * s
            cols.append([(off, 1 / (1 + H))])
            diff.append([(off, 1 / (1 + H)), (z, -omega * w)])
            off += 1
        add(poly, original[f], cols, mult)
        add(poly, cost[f], diff, mult)
    assert off == z
    return {ij: (x if ij[0] == ij[1] else x / 2) for ij, x in poly.items() if x}


def second_inertia(A, n, allowed):
    """A different order and a Frobenius error estimate, with integer products."""
    scale = 1 << 64
    shift = 1 << (192 - 25)
    # Reverse order before graph ordering. SuperLU is only a proposer.
    i, j = (n - 1 - np.array(s) for s in zip(*A))
    B = sp.csc_matrix((list(map(float, A.values())), (i, j)), shape=(n, n))
    assert (i <= j).all()
    M = B + sp.triu(B, 1).T - 2.0**-25 * sp.eye(n)
    lu = sla.splu(
        M.tocsc(),
        permc_spec="MMD_AT_PLUS_A",
        diag_pivot_thresh=0.0,
        options={"SymmetricMode": True, "Equil": False},
    )
    order = lu.perm_c.tolist()[::-1]
    assert sorted(order) == list(range(n)) and np.array_equal(lu.perm_r, lu.perm_c)
    D = [round(float(x) * scale) for x in lu.U.diagonal()]
    assert len(D) == n and all(D) and sum(z < 0 for z in D) == allowed
    L = lu.L.tocsc()
    L.sort_indices()
    assert L.shape == (n, n)
    ptr = L.indptr.tolist()
    ind = L.indices.tolist()
    vals = [round(float(x) * scale) for x in L.data]
    assert ptr[0] == 0 and ptr[-1] == len(ind) == len(vals)

    residue = [defaultdict(int) for _ in range(n)]
    for (u, w), x in A.items():
        assert 0 <= w <= u < n
        a, b = sorted((order[u], order[w]))
        residue[b][a] = round(x * scale**3)
    for r in range(n):
        residue[r][r] -= shift
    for k, (s, t) in enumerate(pairwise(ptr)):
        assert s < t and ind[s] == k and vals[s] == scale
        assert all(ind[z - 1] < ind[z] < n for z in range(s + 1, t))
        for row in range(s, t):
            y = vals[row] * D[k]
            target = residue[ind[row]]
            for q in range(s, row + 1):
                target[ind[q]] -= y * vals[q]
    sq = sum(
        x * x * (1 if i == j else 2) for i, row in enumerate(residue) for j, x in row.items()
    )
    # At most n extra scaled units in Frobenius norm from initial rounding.
    err = isqrt(sq) + 1 + n
    assert err < shift, float(F(err, shift))
    print(
        "Reverse order, dimension, negative pivots, upper Frobenius error / shift",
        n,
        allowed,
        display(F(err, shift)),
    )


def trace_controls(src, field):
    # On this representative a change on the mirror affects both sides.
    # The same change on the first 48-arm affects only one of three traces.
    patches = src.topo[0]
    key = list(field.u)[1]
    assert patches[key][0] == 0
    assert alt.direct_lift(patches, field.u, field.sig) == field.lift
    failures = []
    for j in [210, 10]:  # (10,0), (0,10)
        row = field.u[key].copy()
        assert row[j]
        row[j] = -row[j]
        samples = {**field.u, key: row}
        changed = expand(src.topo, field.sig, samples)
        assert changed == alt.direct_lift(patches, samples, field.sig)
        count = seams(src.topo, changed)
        assert count == alt.count_errors(patches, changed)
        failures.append(count)
    assert failures == [0, 16]
    print("Flip one representative, failed knots on mirror / on arm a", *failures)


def main(root):
    src = Input(root)
    src.verify(root)
    grid = mesh(src)
    parts = lower.stencils(src, grid)
    table = json.loads((HERE / "fields.json").read_bytes())
    for i, sig in enumerate(SIGNS):
        field = Field(src, sig, table[v.label(sig)])
        trace_controls(src, field)
        est = Estimates(src, grid, field)
        alt_parts = alternate(src, field, est, LAMBDA[i])
        for kind, (u, w) in enumerate(zip(parts, alt_parts, strict=True)):
            assert u == w, kind
        A, n, r = lower.assemble(src, field, parts, est)
        assert independent(src, field, est, alt_parts) == A
        print("Same local stencils, gains checked, identical nonzero coefficients", len(A))
        second_inertia(A, n, r)
    print("PASS: internal cross-check of extended comparisons")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
