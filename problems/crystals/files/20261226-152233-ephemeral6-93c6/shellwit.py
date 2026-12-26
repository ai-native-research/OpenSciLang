"""Independent re-check of the shell-displaced FCC witnesses (W1, W2, W3).

Built only from the definition in record 20261226-105642-uknownperson-6cd9, section 3:
labels z in Z^3 with even coordinate sum, q=|z|^2/2 in [1,Q]; point lambda_q z/sqrt2,
lambda_q = d0 + h m_q, m_1 = 1,
m_q = max({0} U {m_p (q-p-1)/(q-p+1) : p<q occupied, (q-p-1)^2 <= 4p}).
Checks: every pair (including the centre) has squared distance >= d0^2, exactly,
and S/2 = 1/2 sum V(|x|), V(r)=r^-12-2r^-6, as an exact rational.
Pairs: a KD-tree lists all pairs with float distance < d0+1e-3; all of these are
checked with exact integers. Pairs not listed have float distance >= d0+1e-3, and the
float error (coordinates < 30, double precision) is below 1e-12, so they are fine.
"""
import sys
from fractions import Fraction as F
from math import gcd, isqrt
import numpy as np
from scipy.spatial import cKDTree


def build(Q, d0, h):
    L = isqrt(2 * Q)
    labs = []
    for a in range(-L, L + 1):
        for b in range(-L, L + 1):
            for c in range(-L, L + 1):
                n = a * a + b * b + c * c
                if (a + b + c) % 2 == 0 and 2 <= n <= 2 * Q:
                    labs.append((a, b, c))
    occ = sorted({(a * a + b * b + c * c) // 2 for a, b, c in labs})
    m = {}
    for q in occ:
        if q == 1:
            m[q] = F(1)
            continue
        best = F(0)
        for p in m:
            if (q - p - 1) ** 2 <= 4 * p:
                best = max(best, m[p] * F(q - p - 1, q - p + 1))
        m[q] = best
    lam = {q: d0 + h * m[q] for q in occ}
    D = 1
    for v in lam.values():
        D = D * v.denominator // gcd(D, v.denominator)
    k = {q: lam[q] * D for q in occ}
    assert all(x.denominator == 1 for x in k.values())
    k = {q: int(x) for q, x in k.items()}
    P = [(k[(a*a+b*b+c*c)//2] * a, k[(a*a+b*b+c*c)//2] * b, k[(a*a+b*b+c*c)//2] * c) for a, b, c in labs]
    return labs, occ, m, lam, D, P


def check(name, Q, d0, h, bound):
    labs, occ, m, lam, D, P = build(Q, d0, h)
    pts = [(0, 0, 0)] + P
    thr = 2 * (d0 * D) ** 2  # |P-P'|^2 >= 2 (D d0)^2  <=> distance >= d0
    assert thr.denominator == 1
    thr = int(thr)
    X = np.array(pts, dtype=np.float64) / (D * 2 ** 0.5)
    tree = cKDTree(X)
    cand = tree.query_pairs(float(d0) + 1e-3, output_type='ndarray')
    mind = None
    eq = 0
    for i, j in cand:
        a, b = pts[i], pts[j]
        s = (a[0]-b[0])**2 + (a[1]-b[1])**2 + (a[2]-b[2])**2
        if mind is None or s < mind:
            mind = s
        if s == thr:
            eq += 1
        assert s >= thr, (name, i, j, s, thr)
    # distinctness of labels -> distinct points (k_q>0)
    assert len(set(pts)) == len(pts)
    # exact half sum, grouped by shell
    cnt = {}
    for a, b, c in labs:
        q = (a*a+b*b+c*c)//2
        cnt[q] = cnt.get(q, 0) + 1
    S = F(0)
    for q, n in cnt.items():
        s = q * lam[q] ** 2  # |x|^2 = lambda^2 |z|^2 / 2
        S += n * (1 / s ** 6 - 2 / s ** 3)
    half = S / 2
    print(f"{name}: Q={Q} d0={d0} h={h} shells={len(occ)} neighbours={len(labs)} D={D}")
    print(f"  candidate pairs (float < d0+1e-3) {len(cand)}, min dist^2 = {F(mind, 2*D*D)} = {mind/(2*D*D):.12f}, pairs at exactly d0: {eq}")
    print(f"  min centre radius^2 = {min(q*lam[q]**2 for q in occ)}")
    print(f"  S/2 = {float(half):.15f}; S/2 < {bound}: {half < F(bound)}")
    lo = F(int(half * 10**12) - (1 if half < 0 else 0), 10**12)
    print(f"  S/2 in [{float(lo):.12f}, {float(lo + F(1,10**12)):.12f}]")
    return half, mind, D, m


if __name__ == "__main__":
    W = [("W1", 15, F(972, 1000), F(21, 1000)),
         ("W2", 220, F(981, 1000), F(13, 1000)),
         ("W3", 220, F(970, 1000), F(23, 1000))]
    for name, Q, d0, h in W:
        check(name, Q, d0, h, "-8.617")
    # negative control: W2 with h=0 (plain FCC ball scaled by 0.981) must NOT reach -8.617
    half, *_ = check("W2-h0-control", 220, F(981, 1000), F(0), "-8.617")
    # negative control: requiring 0.98101 on W2 must fail
    labs, occ, m, lam, D, P = build(220, F(981, 1000), F(13, 1000))
    pts = [(0, 0, 0)] + P
    X = np.array(pts, dtype=np.float64) / (D * 2 ** 0.5)
    c = cKDTree(X).query_pairs(0.98101, output_type='ndarray')
    print("control: pairs with float distance < 0.98101 in W2:", len(c))
