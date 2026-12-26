"""Optional search for integer trials; only check_m.py can certify them.
Usage: python -B propose.py INPUT > candidate.json
"""

import argparse
import json
import sys
from collections import Counter, defaultdict, deque
from contextlib import redirect_stdout
from itertools import product
from math import lcm

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from inputs import SCALE as S
from inputs import configure


def search_arguments():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input")
    return p.parse_args()


if __name__ == "__main__":
    with redirect_stdout(sys.stderr):
        configure(search_arguments().input)

from geometry import area0, verify
from mesh import triangles
from topology import (
    FOURTH,
    FURTHER,
    GUARD,
    LEAD,
    OTHER,
    PAIR,
    SIDES,
    M,
    acts,
    eliminate,
    knots,
    motion,
    names,
    ordered,
    push,
    rt,
    seam_errors,
    sector,
)


def p1space(t, s):
    ws = sector(t, s)
    blocks, r, _p, _ncr, _ps = ws

    def vals(f, q, end):
        side = f[3][q]
        return {(x, end ^ int(names[f[1]][q].startswith("-"))): v for x, v in side.items()}

    eq = []
    for block in blocks:
        for i in range(4):
            (q, c), (d, e) = [(q, z.index(i)) for q, z in enumerate(SIDES) if i in z]
            eq.append(
                list(vals(block, q, c).items()) + [(k, -z) for k, z in vals(block, d, e).items()]
            )
    maps, nv = eliminate(eq, list(product(range(r), range(2))))
    first = nv + 19 * r
    scale = defaultdict(lambda: 1)
    for row in maps.values():
        for key, z in row.items():
            scale[key] = lcm(scale[key], z.denominator)
    for *_, sides, w in blocks:
        for col in sides:
            for key, z in col.items():
                for t0 in range(19):
                    i = nv + 19 * key + t0
                    scale[i] = lcm(scale[i], z.denominator)
    n = first + 361 * len(blocks)
    out = []
    for j, b in enumerate(blocks):
        k, f, mult, sides, w = b
        rows = [None] * 441
        for q in range(4):
            flip = names[f][q].startswith("-")
            for i in range(21):
                x = knots[i][q]
                if i in (0, 20):
                    c = Counter()
                    for k0, a in vals(b, q, i // 20).items():
                        for h, v in maps[k0].items():
                            c[h] += a * v
                    v = {z: x for z, x in c.items() if x}
                else:
                    v = {nv + 19 * z + (19 - i if flip else i - 1): a for z, a in sides[q].items()}
                assert rows[x] is None or rows[x] == v
                rows[x] = v
        for u, v in product(range(1, 20), repeat=2):
            rows[21 * u + v] = {first + 361 * j + 19 * (u - 1) + v - 1: 1}
        assert not any(c is None for c in rows)
        assert all((v * scale[i]).denominator == 1 for c in rows for i, v in c.items())
        rows = [{i: int(v * scale[i]) for i, v in row.items()} for row in rows]
        ii, jj, dd = zip(*((i, a, v) for i, row in enumerate(rows) for a, v in row.items()))
        R = sp.csc_matrix((np.array(dd, dtype="int64"), (ii, jj)), shape=(441, n))
        out.append((k, f, mult, w, rows, R))
    return ws, n, out


def approx_local(mom):
    K = np.zeros((3, 441, 441))
    M0 = K.copy()
    for f, tt in enumerate(triangles()):
        for v in tt:
            ix = np.ix_(v.v, v.v)
            K[f][ix] += np.array(v.st, dtype=float) / float(v.beta)
            M0[f][ix] += float(v.area * (v.l + v.r) / 24) * (np.eye(3) + 1)
        for q, s in enumerate(names[f]):
            if s in ("", "8"):
                continue
            h = [z[q] for z in knots]
            if s.startswith("-"):
                h.reverse()
            for j in range(20):
                i0, i1 = h[j : j + 2]
                if j == 19:
                    i0, i1 = i1, i0
                m = mom[s.lstrip("-"), j]
                a, b, c = [float((m[x][0] + m[x + 6][1]) / 2) for x in range(3)]
                K[f, i0, i0] += (a + 2 * b + c) / 4
                K[f, i1, i1] += (a - 2 * b + c) / 4
                K[f, i0, i1] += (a - c) / 4
                K[f, i1, i0] += (a - c) / 4
        K[f] -= ([0.00928, 0.01564, 0][f] / float(area0[f][0])) * M0[f]
    return list(map(sp.csr_matrix, K)), list(map(sp.csr_matrix, M0))


def solve(data, local, count=4):
    ws, n, blocks = data
    p = ws[2]
    K, M0 = local
    C = np.zeros((p, n))
    H = mass = 0
    for k, f, m, w, rows, R in blocks:
        H += m * (R.T @ K[f] @ R)
        mass += m * (R.T @ M0[f] @ R)
        coeff = (M0[f] @ R).sum(axis=0)
        for i, a in w.items():
            C[i] += m * float(a) * np.asarray(coeff).ravel()
    if p:
        H = sp.bmat([[H, sp.csr_matrix(C.T)], [sp.csr_matrix(C), None]], format="csc")
        mass = sp.block_diag([mass, sp.csr_matrix((p, p))], format="csc")
    d, V = sla.eigsh(H, k=count, M=mass, sigma=0, which="LM", tol=1e-11, rng=337)
    return d, V[:n]


def extend(t, s, init):
    full = dict(init)
    queue = deque(full)
    while queue:
        k = queue.popleft()
        assert all(type(x) is int for x in full[k])
        for g, v in zip(acts, rt(s) + tuple(1 - 2 * x for x in t)):
            u, h = g[k]
            z = full[k] if h * v == 1 else [-a for a in full[k]]
            if u in full:
                assert full[u] == z
            else:
                full[u] = z
                queue.append(u)
    for k in ordered:
        full.setdefault(k, [0] * 441)
    assert len(full) == 960
    for g, v in zip(acts, rt(s) + tuple(1 - 2 * x for x in t)):
        for k, w in full.items():
            u, h = g[k]
            assert full[u] == (w if h * v == 1 else [-x for x in w])
    assert not seam_errors(full)
    return full


def candidate(t, s, data, V):
    x = [round(float(v) * S) for v in V]
    out = {}
    for k, f, m, w, rows, R in data[2]:
        out[k] = [sum(x[i] * a for i, a in row.items()) for row in rows]
    return extend(t, s, out)


def projected(t, s, field, sw):
    assert t == M and s[0] != s[1] and sw in (1, -1)
    im = push(field, motion((1, 0, 2)))
    out = {k: [a + sw * b for a, b in zip(field[k], im[k])] for k in field}
    assert push(out, motion((1, 0, 2))) == {k: [sw * v for v in row] for k, row in out.items()}
    assert not seam_errors(out)
    return out


def propose():
    mom, _ = verify()
    print("Floating search only. NumPy", np.__version__, "SciPy", sys.modules["scipy"].__version__)
    local = approx_local(mom)
    out = {}
    for s in (LEAD, PAIR, FOURTH, GUARD, FURTHER, OTHER):
        t = M
        data = p1space(t, s)
        d, V = solve(data, local)
        print("proposal", s, d)
        field = candidate(t, s, data, V[:, 0])
        if s[0] != s[1]:
            image = push(field, motion((1, 0, 2)))
            parity = 1 if s in (LEAD, GUARD) else -1
            count = sum(
                1 for k, val in field.items() for a, b in zip(val, image[k]) if a != parity * b
            )
            print("unprojected swap defects", count)
            if count:
                field = projected(t, s, field, parity)
        out[s] = [[k, field[k]] for k, *_ in data[0][0]]
    return out


if __name__ == "__main__":
    with redirect_stdout(sys.stderr):
        table = propose()
    print(json.dumps(table, separators=(",", ":")))
