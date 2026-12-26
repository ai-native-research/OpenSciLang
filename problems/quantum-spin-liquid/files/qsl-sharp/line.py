"""Sharp inverse bounds for the 4x4 square. dainuofei, CC BY 4.0.
Numeric proposals are checked by integer arithmetic. See proof.md.
"""

import sys
from fractions import Fraction as Q
from hashlib import sha256
from math import isqrt
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "qsl-open-audit"))
from witness import CSV, PAIRS, TYPES, apply, dot, published, swaps

DIGEST = "232fef6a430bad8772382e574c6a4b981783c6e4246483797725e97e6f60f33a"


def check_data():
    require(sha256(CSV.read_bytes()).hexdigest() == DIGEST, "thresholds assume this CSV")
    require(len(PAIRS) == 42 and S % 20 == 0, "conventions")


def decimal(x, places=32, *, lower=False):
    """Directed fixed-point formatting for positive quantities."""
    require(x >= 0 and type(x) in (Q, int), "exact display")
    scale = 10**places
    z = x * scale // 1 if lower else -(-x * scale // 1)
    return f"{z // scale}.{z % scale:0{places}d}"


M = len(PAIRS)
EPS = Q(1, 10**8)
S = 10**44
V = 10**51
GRID = 10**38
ETA = Q(1, 10**42)
I = list(range(M))


def require(ok, where):
    if not ok:
        raise ArithmeticError(where)


def up(a, scale=10**52):
    return Q(-(-a * scale // 1), scale)


def sqrtup(a, scale=10**52):
    return Q(isqrt(a.numerator * scale**2 // a.denominator) + 1, scale)


def gauge(A, J, j):
    return A - A[:, j, None] * (J[None, :] / J[j])


def high(k):
    return 0 if k else 3


def pair(k, sign):
    if k:
        return (12, 27) if sign > 0 else (27, 12)
    if sign == 1:
        return 14, 25
    return 18, 22


def cg(H, E, v, b):
    op = sla.LinearOperator(H.shape, lambda x: H @ x - E * x + v * (v @ x), dtype=float)
    u, flag = sla.cg(op, b, rtol=2e-14)
    require(flag == 0, "CG")
    return u - v * (v @ u)


class Sample:
    def __init__(self, k):
        self.k = k
        check_data()
        self.csv = published(CSV)[k]
        self.base = [S if h == 1 else S * k // 20 for h in TYPES]
        self.total = sum(self.base)
        self.cut = Q("-7.1") if k else Q("-8.9")
        self.T = Q({0: "0.006025", 10: "0.001999", 11: "0.001540"}[k])
        self.initial, self.maps = swaps()
        self.n = len(self.initial)
        self.perm = np.tile(np.arange(self.n), (M, 1))
        for row, p in zip(self.perm, self.maps, strict=True):
            a, b = np.array(p).T
            row[a], row[b] = b, a
        self.order = np.tile(np.arange(self.n), M)
        self.active = self.order != self.perm.ravel()

    def matrix(self, A):
        # H = sum J P /2 - (sum J) I /4.
        p = self.active
        b = np.repeat(np.array(A, dtype=float) / (2 * S), self.n)[p]
        a = sp.csr_matrix((b, (self.order[p], self.perm.ravel()[p])), shape=(self.n, self.n))
        return a + sp.diags(self.total / (4 * S) - np.asarray(a.sum(axis=1)).ravel(), format="csr")


class State:
    def __init__(self, data, offset, seed=None):
        require(
            len(offset) == M and all(type(x) is int for x in offset) and sum(offset) == 0, "scale"
        )
        self.data = data
        self.offset = offset
        self.tau = Q(sum(map(abs, offset)), S)
        self.A = [u + x for u, x in zip(data.base, offset, strict=True)]
        self.a = np.array(self.A, dtype=float) / S
        self.H = data.matrix(self.A)
        if seed is None:
            _, u = sla.eigsh(self.H, k=1, which="SA", v0=np.array(data.initial, float), tol=5e-15)
            seed = u[:, 0]
        v = [round(float(x) * V) for x in seed]
        for _ in range(5):
            # (sum A) I - 2 sum A(I-P) = 4S H.
            n = dot(v, v)
            b = apply(v, data.maps, self.A)
            c = dot(v, b)
            rho = Q(data.total * n - 2 * c, 4 * S * n)
            var = Q(n * dot(b, b) - c * c, 4 * S**2 * n * n)
            de = data.cut - self.tau / 2 - rho
            require(var >= 0 and de > 0 and rho > -20, "trial")
            if var < (ETA * de) ** 2:
                break
            x = np.array(v, float) / float(n) ** 0.5
            err = np.array([n * w - c * t for t, w in zip(v, b)], float) / (2 * S * n)
            diff = cg(self.H, float(rho), x, err)
            v = [t + round(float(y)) for t, y in zip(v, diff, strict=True)]
        require(var < (ETA * de) ** 2 and var < ETA * de, "trial residual")
        self.gap = -up(-de)
        require(self.gap > data.T + self.tau, "uniform isolation")
        self.v, self.n, self.rho, self.var = v, n, rho, var
        self.vec = np.array(v, float) / float(n) ** 0.5
        self.p = [n - sum((v[i] - v[j]) ** 2 for i, j in cycles) for cycles in data.maps]
        self.C = [Q(2 * p - n, 4 * n) for p in self.p]
        require(dot(self.C, self.A) == S * rho, "means")
        self.err = [c - t for c, t in zip(self.C, data.csv, strict=True)]
        self.dist = max(map(abs, self.err)) + ETA

    def response(self):
        v = self.vec
        p = np.array(self.p, float) / self.n
        w = (v[self.data.perm] - p[:, None] * v) / 2
        x = np.array([cg(self.H, float(self.rho), v, b) for b in w])
        mat = 2 * w @ x.T
        y = np.linalg.inv((mat + mat.T) / 2 + 1) - np.outer(self.a, self.a) / (self.a.sum() ** 2)
        self.x, self.y = x, y
        return self

    def move(self, aim, j, margin=Q(1, 10**34)):
        scale = EPS - margin
        y = gauge(self.y, self.a, j)
        a = self
        for _ in range(16):
            e = np.array([float(b - scale * t) for b, t in zip(a.err, aim)])
            e[j] = 0
            if abs(e).max() < 1e-38:
                return a
            inc = y @ e
            v = [u + round(float(x) * S) for u, x in zip(a.offset, inc, strict=True)]
            v[j] -= sum(v)
            a = State(self.data, v, a.vec)
        raise ArithmeticError("target")
