"""Optional floating search for P1 test fields. Writes JSON to stdout.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. No bound uses eigenvalue
accuracy here. check_x.py reads integers only and checks the entire lift.
"""

import json
import sys
from collections import defaultdict
from contextlib import redirect_stdout
from itertools import combinations, product
from math import prod

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from model import AREA, SCALE, SIGNS, Input, edges, node, v, vertices


def basis(topo, sig):
    patches, links, fibers, perms, _ = topo
    corners = defaultdict(set)
    for key, (_, pair) in patches.items():
        for pt in key:
            corners[(pt,)].update(pair)
    fibers = {**fibers, **corners}
    chi = {g: (-1) ** g[1] * prod(t for t, z in zip(sig, g[0]) if z < 0) for g in v.GROUP}

    def act(key, g):
        return tuple(v.move(p, g) for p in key)

    done, coords, n = set(), {}, 0
    for key, ids in fibers.items():
        if key in done:
            continue
        stab = [g for g in v.GROUP if act(key, g) == key]
        cols = v.signed_orbits(sorted(ids), stab, perms, chi)
        width = {4: 361, 2: 19, 1: 1}[len(key)]
        for g in v.GROUP:
            target = act(key, g)
            done.add(target)
            inv = {perms[g][i]: i for i in ids}
            for a, b in combinations(sorted(fibers[target]), 2):
                row = []
                for j, col in enumerate(cols):
                    factor = chi[g] * (col.get(inv[a], 0) - col.get(inv[b], 0))
                    if factor:
                        row.append((n + j * width, factor))
                assert coords.setdefault((target, (a, b)), row) == row
        n += width * len(cols)

    def local(key, pair, i, j):
        if i in (0, 20) and j in (0, 20):
            k, t = (key[i // 20 + 2 * (j // 20)],), 0
        elif i in (0, 20) or j in (0, 20):
            if j in (0, 20):
                q, t = (0 if j == 0 else 3), i
            else:
                q, t = (1 if i == 0 else 2), j
            k, rev = links[key, q]
            t = 19 - t if rev else t - 1
        else:
            k, t = key, (i - 1) * 19 + j - 1
        return [(x + t, w) for x, w in coords[k, pair]]

    _, tests, reps, _ = v.sector(topo, sig)
    maps = []
    for key, num in reps:
        f, pair = patches[key]
        a, b = pair
        weights = [t.get(a, 0) - t.get(b, 0) for t in tests]
        rows = [
            (node(i, j), k, w)
            for i, j in product(range(21), repeat=2)
            for k, w in local(key, pair, i, j)
        ]
        ii, jj, ww = zip(*rows) if rows else ([], [], [])
        R = sp.csr_matrix((np.array(ww, dtype=np.int64), (ii, jj)), shape=(441, n))
        maps.append((key, f, num, weights, R))
    return n, len(tests), maps


def stencils(source):
    K, M = np.zeros((2, 3, 441, 441))
    for f, _, _, vs, z, area, det, _, lo, hi, _ in vertices(source.d):
        ids = [node(*p) for p in vs]
        g = np.array(z, dtype=float)
        K[f][np.ix_(ids, ids)] += g @ g.T / float(4 * area * det)
        M[f][np.ix_(ids, ids)] += (np.eye(3) + 1) * float(area * (lo + hi) / 24)
    U = np.array([[0.5, 0.5], [0.5, -0.5]])
    for f, a, b, m in edges(source.rows):
        x, y, z = [float(sum(t) / 2) for t in m[:3]]
        K[f][np.ix_([a, b], [a, b])] += U.T @ np.array([[x, y], [y, z]]) @ U
    for j, price in enumerate([0.00927, 0.01564, 0]):
        K[j] -= price / float(AREA[j][0]) * M[j]
    return list(map(sp.csr_matrix, K)), list(map(sp.csr_matrix, M))


def generate(topo, sig, K, B):
    n, r, maps = basis(topo, sig)
    A = M = 0
    W = np.zeros((r, n))
    for key, f, num, ww, R in maps:
        A += num * (R.T @ K[f] @ R)
        M += num * (R.T @ B[f] @ R)
        W += num * np.outer(ww, (B[f] @ R).sum(axis=0))
    if r:
        A = sp.bmat([[A, sp.csr_matrix(W.T)], [sp.csr_matrix(W), None]], format="csc")
        M = sp.block_diag([M, sp.csr_matrix((r, r))], format="csc")
    e, x = sla.eigsh(A, k=3, M=M, which="LM", sigma=0, tol=1e-10, rng=123)
    print("Proposal only", v.label(sig), n, r, e, file=sys.stderr)
    y = x[:n, 0]
    if y[np.argmax(abs(y))] < 0:
        y = -y
    y = np.rint(y * SCALE).astype(np.int64)
    return [[key, (R @ y).tolist()] for key, f, num, ww, R in maps]


if __name__ == "__main__":
    with redirect_stdout(sys.stderr):
        src = Input(sys.argv[1])
        pair = stencils(src)
        out = {v.label(s): generate(src.topo, s, *pair) for s in SIGNS}
    print(json.dumps(out, separators=(",", ":")))
