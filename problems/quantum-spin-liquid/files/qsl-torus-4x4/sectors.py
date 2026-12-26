"""Signed orbit bases for the 16-spin square. dainuofei, CC BY 4.0."""

from collections import deque
from dataclasses import dataclass
from itertools import combinations, combinations_with_replacement, product

import numpy as np
from scipy import sparse
from scipy.linalg import eigh

if not __debug__:
    raise RuntimeError("Assertions are part of the checks. Run without -O.")

N = 16
PAIRS = list(combinations(range(N), 2))
STATES = np.array([b for b in range(1 << N) if b.bit_count() == 8], dtype=np.int64)
DIM = len(STATES)
assert DIM == 12870
INDEX = np.full(1 << N, -1, dtype=np.int64)
INDEX[STATES] = np.arange(DIM)
ID = np.arange(DIM)
SIGN = {1: "+", -1: "-"}
PM = (1, -1)


def sites(fn):
    """Map old site to new site."""

    def num(x, y):
        return x % 4 + 4 * (y % 4)

    return [num(*fn(i % 4, i // 4)) for i in range(N)]


def lift(p):
    assert sorted(p) == list(range(N))
    image = sum(((STATES >> i) & 1) << j for i, j in enumerate(p))
    q = INDEX[image]
    assert np.array_equal(np.sort(q), ID)
    return q


def swap(i, j):
    # The permutation acts on all M=0 bit strings.
    d = ((STATES >> i) ^ (STATES >> j)) & 1
    return INDEX[STATES ^ (d * ((1 << i) | (1 << j)))]


def bonds(periodic):
    out = [[], []]
    for i, j in PAIRS:
        d = [abs(i % 4 - j % 4), abs(i // 4 - j // 4)]
        if periodic:
            d = [min(x, 4 - x) for x in d]
        if max(d) == 1:
            out[sum(d) - 1].append((i, j))
    assert list(map(len, out)) == ([32, 32] if periodic else [24, 18])
    # Compare with a directed construction, including both diagonal slopes.
    for ref, directions in zip(out, [[(1, 0), (0, 1)], [(1, 1), (1, -1)]]):
        check = []
        for i in range(N):
            for dx, dy in directions:
                x, y = i % 4 + dx, i // 4 + dy
                if periodic or (0 <= x < 4 and 0 <= y < 4):
                    check.append(tuple(sorted((i, x % 4 + 4 * (y % 4)))))
        assert sorted(check) == ref
    return tuple(out)


def h4(edges):
    """4 sum B_ij, in the original M=0 basis, including duplicates if any."""
    row, col = [], []
    diag = np.full(DIM, len(edges), dtype=np.int64)
    for i, j in edges:
        p = swap(i, j)
        k = ID[p != ID]
        row.append(k)
        col.append(p[k])
        diag[k] -= 2
    r = np.concatenate(row)
    c = np.concatenate(col)
    H = sparse.csr_matrix((np.full(len(r), 2, dtype=np.int64), (r, c)), shape=(DIM, DIM))
    H.setdiag(diag)
    H.eliminate_zeros()
    assert (H != H.T).nnz == 0 and np.all(H @ np.ones(DIM, dtype=np.int64) == len(edges))
    return H


def spin2():
    A = h4(PAIRS)
    assert np.all(A.data % 2 == 0)
    A.data //= 2
    A.setdiag(A.diagonal() + 12)
    return A


def signed_basis(generators):
    """Each orbit gives one +/-1 column or zero if its signs conflict."""
    moves = [(p.tolist(), s) for p, s in generators]
    parity = [0] * DIM
    rows, cols, vals, first = [], [], [], []
    for root in range(DIM):
        if parity[root]:
            continue
        queue = deque([root])
        parity[root] = 1
        orbit = []
        valid = True
        while queue:
            i = queue.popleft()
            orbit.append(i)
            for p, s in moves:
                j = p[i]
                t = parity[i] * s
                if parity[j] == 0:
                    parity[j] = t
                    queue.append(j)
                elif parity[j] != t:
                    valid = False
        if valid:
            rows.extend(orbit)
            cols.extend([len(first)] * len(orbit))
            vals.extend(parity[i] for i in orbit)
            first.append(root)
    Q = sparse.csr_matrix((np.asarray(vals, dtype=np.int64), (rows, cols)), shape=(DIM, len(first)))
    assert np.max(np.diff(Q.indptr)) <= 1 and np.max(np.abs(Q.data)) == 1
    for p, s in generators:
        assert (Q[p] != s * Q).nnz == 0
    return Q, first


@dataclass
class Block:
    label: str
    copies: int
    Q: sparse.csr_matrix
    d: np.ndarray  # Q.T Q = diag(d)
    h: np.ndarray  # H4 Q = Q h  (nearest neighbours)
    j: np.ndarray  # similarly for the diagonals
    spin: np.ndarray  # S_tot^2

    @property
    def n(self):
        return len(self.d)

    def eigen(self, a, b, count=1, c=0):
        """Trial eigenpairs for a H1 + b H2 + c S^2. Vectors in unnormalised Q basis."""
        root = np.sqrt(self.d)
        M = (float(a) * self.h + float(b) * self.j) * 0.25
        if c:
            M += float(c) * self.spin
        M *= root[:, None] / root[None, :]
        k = None if count >= self.n else [0, count - 1]
        val, v = eigh(M, subset_by_index=k, overwrite_a=True, check_finite=False)
        return val, v / root[:, None]


class Square:
    def __init__(self, periodic):
        self.periodic = periodic
        self.nn, self.nnn = bonds(periodic)
        self.H = h4(self.nn)
        self.J = h4(self.nnn)
        self.S = spin2()
        self.blocks = {}
        self.build()

    def build(self):
        # Reflections through x=0 or y=0 on the torus, through the centre if open.
        shift = 0 if self.periodic else 3
        rx = lift(sites(lambda x, y: (shift - x, y)))
        ry = lift(sites(lambda x, y: (x, shift - y)))
        xy = lift(sites(lambda x, y: (y, x)))
        tx = lift(sites(lambda x, y: (x + 1, y)))
        ty = lift(sites(lambda x, y: (x, y + 1)))
        flip = INDEX[(2**N - 1) ^ STATES]
        for op in [flip, rx, ry, xy] + ([tx, ty] if self.periodic else []):
            for M in (self.H, self.J, self.S):
                assert (M[op][:, op] != M).nnz == 0

        def axes(t, r):
            if not self.periodic:
                return {SIGN[s]: [(r, s)] for s in PM}
            out = {n + SIGN[s]: [(t, 1 if n == "0" else -1), (r, s)] for n in "02" for s in PM}
            out["1"] = [(t[t], -1), (r, 1)]
            return out

        X, Y = axes(tx, rx), axes(ty, ry)
        all_columns = []
        for x, y in combinations_with_replacement(X, 2):
            for f, z in product(PM, PM if x == y else [0]):
                ops = [(flip, f)] + X[x] + Y[y] + ([(xy, z)] if z else [])
                Q, first = signed_basis(ops)
                d = np.asarray(Q.multiply(Q).sum(axis=0)).ravel()
                assert min(d) >= 1 and max(d) <= (256 if self.periodic else 16)

                def restrict(M, Q=Q, first=first):
                    A = M @ Q
                    R = A[first, :]
                    assert (Q @ R != A).nnz == 0
                    assert np.max(np.asarray(abs(R).sum(axis=1))) <= (192 if M is self.S else 96)
                    return R.toarray()

                partners = [Q]
                for axis, t in [(x, tx), (y, ty)]:
                    if axis == "1":
                        partners += [A[t] for A in partners]
                if x != y:
                    partners += [A[xy] for A in partners]
                all_columns.extend(partners)
                label = f"{x}/{y}/{SIGN.get(z, '0')}/{SIGN[f]}"
                self.blocks[label] = Block(
                    label, len(partners), Q, d, *map(restrict, (self.H, self.J, self.S))
                )
        full = sparse.hstack(all_columns, format="csr")
        assert full.shape == (DIM, DIM)
        gram = full.T @ full
        gram.eliminate_zeros()
        assert gram.nnz == DIM and np.all(gram.diagonal() > 0)
