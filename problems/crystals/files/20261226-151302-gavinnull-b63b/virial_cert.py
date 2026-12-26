"""Exact/interval certificate for the virial-transferred local bound.

Claim: for every real lam there is a finite set Q (centre 0 not in Q) with all
distances |x| and |x - y| at least D = 607/625 = 0.9712 such that
    sum_{x in Q} V_lam(|x|) < 2 * E_LOW,   V_lam(r) = V(r) + lam * r * V'(r),
V(r) = r^-12 - 2 r^-6, E_LOW a proved strict lower bound for e_HCP.
Each Q gives the line S + lam*W, S = sum V(|x|), W = sum |x| V'(|x|) = sum(12|x|^-6 - 12|x|^-12).

Configurations (all invariant under the point group D3h of an HCP site, so the
force on the centre is exactly zero):
  ideal R      ideal HCP with nearest-neighbour distance D, points with |x| <= R*D;
               12|x|^2/D^2 = q = 3u^2 + v^2 + 8k^2 (integers), exact rational |x|^2.
  shift c R    the same set moved radially, x -> x + c x/|x|, rational c.
Spacing: differences of ideal-HCP points also have q >= 12 (proof in the record;
sanity-checked below); the radial shift does not shorten any distance (lemma of
record 20261226-111829-gavinnull-2c6a).
All sums are enclosed with integer arithmetic in units of 2^-P.
Usage: python virial_cert.py [--only-ideal | --only-shift] [--margin X]
  --margin X  also require a per-atom margin X (negative control: must fail if X is too large)
"""
import sys
from fractions import Fraction as Fr
from math import isqrt
from collections import Counter

P = 200
ONE = 1 << P
D = Fr(607, 625)
E_LOW = Fr('-8.6110704593713856049165582681121545903300')  # e_HCP > E_LOW
args = sys.argv[1:]
only = 'ideal' if '--only-ideal' in args else 'shift' if '--only-shift' in args else None
margin = Fr(args[args.index('--margin') + 1]) if '--margin' in args else Fr(0)
T = 2 * (E_LOW - margin)

R_IDEAL = 80
R_SHIFT = 40
SHIFTS = ['0.0005', '0.001', '0.0015', '0.002', '0.003', '0.004', '0.006', '0.008', '0.010', '0.012', '0.016', '0.020']

def qshells(qmax):
    # k integer, e = k mod 2, v = 3j + e, u = 2i + j + e: u runs over integers with u = j + e (mod 2)
    M = isqrt(qmax // 8) + 1
    cnt = Counter()
    J = isqrt(qmax) // 3 + 2
    for k in range(-M, M + 1):
        e = k % 2
        for j in range(-J, J + 1):
            v = 3 * j + e
            rest = qmax - v * v - 8 * k * k
            if rest < 0: continue
            U = isqrt(rest // 3)
            for u in range(-U - 1, U + 2):
                if (u - j - e) % 2: continue
                q = 3 * u * u + v * v + 8 * k * k
                if 0 < q <= qmax: cnt[q] += 1
    return cnt

def min_q_of_differences():
    pts = [(2 * i + j + k % 2, 3 * j + k % 2, k) for k in range(-3, 4) for j in range(-4, 5) for i in range(-4, 5)]
    return min(3 * (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + 8 * (a[2] - b[2]) ** 2 for a in pts for b in pts if a != b)

def accumulate(terms):
    """terms: (mult, a6lo, a6hi, a12lo, a12hi) with r^-6 in [a6lo, a6hi]*2^-P etc."""
    Slo = Shi = Wlo = Whi = 0
    for m, a6lo, a6hi, a12lo, a12hi in terms:
        Slo += m * (a12lo - 2 * a6hi); Shi += m * (a12hi - 2 * a6lo)
        Wlo += m * (12 * a6lo - 12 * a12hi); Whi += m * (12 * a6hi - 12 * a12lo)
    return (Fr(Slo, ONE), Fr(Shi, ONE)), (Fr(Wlo, ONE), Fr(Whi, ONE))

def ideal_line(shells, R):
    terms = []
    for q, m in shells.items():
        if q > 12 * R * R: continue
        r2 = D * D * q / 12                      # exact
        n, d = r2.numerator, r2.denominator
        a6 = (d ** 3 << P) // n ** 3; a12 = (d ** 6 << P) // n ** 6
        terms.append((m, a6, a6 + 1, a12, a12 + 1))
    return accumulate(terms)

def shift_line(shells, R, c):
    cl = (c.numerator << P) // c.denominator     # c*2^P in [cl, cl+1)
    terms = []
    for q, m in shells.items():
        if q > 12 * R * R: continue
        r2 = D * D * q / 12
        s = isqrt((r2.numerator << (2 * P)) // r2.denominator)   # sqrt(r2)*2^P in [s, s+2)
        rlo, rhi = s + cl, s + cl + 3                            # r*2^P in [rlo, rhi]
        a6lo = (ONE << (6 * P)) // rhi ** 6; a6hi = (ONE << (6 * P)) // rlo ** 6 + 1
        a12lo = (ONE << (12 * P)) // rhi ** 12; a12hi = (ONE << (12 * P)) // rlo ** 12 + 1
        terms.append((m, a6lo, a6hi, a12lo, a12hi))
    return accumulate(terms)

def envelope_max(lines, sign):
    """Upper line for lam = sign*mu, mu >= 0: U = Shi + mu*b, b = sign*(Whi if sign>0 else Wlo).
    Returns max over mu >= 0 of min_k U_k(mu) (exact), the mu and the active line; None if unbounded."""
    L = [(nm, s, sign * (whi if sign > 0 else wlo)) for nm, s, wlo, whi in lines]
    if min(b for _, _, b in L) >= 0:
        return None
    mu = Fr(0)
    cur = min(L, key=lambda t: (t[1], t[2]))
    best = (cur[1], mu, cur[0])
    while True:
        a0, b0 = cur[1], cur[2]
        nxt = None
        for nm, a, b in L:
            if b < b0:
                x = (a - a0) / (b0 - b)
                if x >= mu and (nxt is None or x < nxt[0] or (x == nxt[0] and b < nxt[1][2])):
                    nxt = (x, (nm, a, b))
        if nxt is None:
            break
        mu, cur = nxt
        val = cur[1] + mu * cur[2]
        if val > best[0]:
            best = (val, mu, cur[0])
    return best

def main():
    print('min q over differences of ideal-HCP points (expect 12):', min_q_of_differences())
    shells = qshells(12 * R_IDEAL * R_IDEAL)
    print('shells with q <= 12*%d^2: %d, points %d' % (R_IDEAL, len(shells), sum(shells.values())))
    lines = []
    if only != 'shift':
        lines.append(('ideal R=%d' % R_IDEAL,) + ideal_line(shells, R_IDEAL))
    if only != 'ideal':
        for c in SHIFTS:
            lines.append(('shift c=%s R=%d' % (c, R_SHIFT),) + shift_line(shells, R_SHIFT, Fr(c)))
    print('\n%-22s %-36s %s' % ('configuration', '(S - 2e_low) enclosure', 'W enclosure'))
    for nm, S, W in lines:
        print('%-22s [%.10e, %.10e]  [%.7f, %.7f]' % (nm, float(S[0] - 2 * E_LOW), float(S[1] - 2 * E_LOW), float(W[0]), float(W[1])))
    flat = [(nm, S[1], W[0], W[1]) for nm, S, W in lines]
    worst = None
    for sign in (+1, -1):
        b = envelope_max(flat, sign)
        side = 'lam >= 0' if sign > 0 else 'lam <= 0'
        if b is None:
            print('%s: no line with W of the needed sign -> NOT covered' % side); worst = None; break
        val, mu, nm = b
        print('%s: max over lam of min_k upper(S_k + lam W_k) - 2e_low = %.9e at lam = %.9f (%s)' % (side, float(val - 2 * E_LOW), float(sign * mu), nm))
        worst = val if worst is None else max(worst, val)
    if worst is not None and worst < T:
        print('PROVED: for every real lam, L_lam(%s)/2 <= e_low - %.9e' % (D, float(E_LOW - worst / 2)))
        if margin: print('  (requested per-atom margin %s holds)' % margin)
    else:
        print('NOT PROVED with these lines' + (' and margin %s' % margin if margin else ''))

main()
