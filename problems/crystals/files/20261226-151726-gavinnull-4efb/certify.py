"""Adaptive all-wavevector certificate (own covering): scaled polar region R1 (||p||_inf <= XI0),
Cartesian cells R2 for the rest of a fundamental domain (mod inversion), and the zero mode Z.
usage: python certify.py BRANCH C0 [XI0] [--interp-factor f]   (f<1 is a deliberately broken control)
"""
import sys, time, pickle, os
import numpy as np
from multiprocessing import Pool
import vhw_core as V

BR = sys.argv[1]; C0 = float(sys.argv[2])
XI0 = float(sys.argv[3]) if len(sys.argv) > 3 and not sys.argv[3].startswith('--') else 1.0
IFAC = 1.0
if '--interp-factor' in sys.argv:
    IFAC = float(sys.argv[sys.argv.index('--interp-factor') + 1])
MAXDEPTH = int(os.environ.get('MAXDEPTH', '9'))
NPROC = int(os.environ.get('NPROC', '8'))
t0 = time.time()
log = lambda *a: print('[%6.1fs]' % (time.time() - t0), *a, flush=True)

bt = V.bond_table(BR, C0)
tc = V.tail_constants(BR)
log('branch', BR, 'c0', C0, 'XI0', XI0, 'bonds', len(bt['ijk']), 'groups', bt['ngroups'], 'tail', tc)
X = bt['X']; eps = bt['eps']; Mabs = bt['Mabs']

# positive / negative parts (upper bounds) of each M_X, from Mabs and Mmid (+radius)
# M+ = (|M| + M)/2, M- = (|M| - M)/2, enlarged by the radius on the diagonal
Mr_diag = np.zeros_like(bt['Mmid']); Mr_diag[:, :3] = 3 * bt['Mrad'].max(1, keepdims=True)
Mpos = (Mabs + bt['Mmid']) / 2 + Mr_diag
Mneg = (Mabs - bt['Mmid']) / 2 + Mr_diag
Mabs2 = Mabs + 2 * Mr_diag


def mat(c6):
    return V.comp6_to_mat(c6)


def lmax(m):
    return np.linalg.eigvalsh(m)[-1]


# ------------------------------------------------------------------ zero mode
def zero_mode():
    nb = len(X)
    Bt = np.zeros((nb, 3, 9))
    x1, x2, x3 = X[:, 0], X[:, 1], X[:, 2]
    Bt[:, 0, 0] = x1; Bt[:, 1, 1] = x2; Bt[:, 2, 2] = x3
    Bt[:, 0, 3] = x2; Bt[:, 1, 3] = x1
    Bt[:, 0, 4] = x3; Bt[:, 2, 4] = x1
    Bt[:, 1, 5] = x3; Bt[:, 2, 5] = x2
    for a in range(3):
        Bt[:, a, 6 + a] = 2 * eps
    M = mat(bt['Mmid'])
    K = 0.5 * np.einsum('nai,nab,nbj->ij', Bt, M, Bt)
    aB = np.abs(Bt)
    # each entry is a sum of 9*nb products of three floats (any reduction order): gamma_{9nb+40}
    Me = mat(bt['Mrad']) + (2e-14 + V.gamma(9 * nb + 40)) * np.abs(M)
    rad = 0.5 * np.einsum('nai,nab,nbj->ij', aB, np.abs(Me), aB).max() * 1.05
    T = np.diag([tc['b1']] * 3 + [2 * tc['b1']] * 3 + [tc['b2']] * 3)
    ok = V.exact_pd(K, T, rad)
    log('zero mode (sym F, o): lam_min(K - tail) = %.6f  rad=%.1e  exact PD: %s' %
        (np.linalg.eigvalsh(K - T)[0], rad, ok))
    # antisymmetric strain (rotation) for reference: K on F = e_x e_y^T - e_y e_x^T
    return ok, np.linalg.eigvalsh(K - T)[0]


# ------------------------------------------------------------------ R1 (scaled polar)
FACES = (0, 1, 2)


def nvec(face, na, nb_):
    n = [0.0, 0.0, 0.0]
    oth = [d for d in range(3) if d != face]
    n[face] = 1.0; n[oth[0]] = na; n[oth[1]] = nb_
    return n


def r1_eval(chunk):
    xi = np.array([c[1] for c in chunk]); ns = np.array([nvec(c[0], c[2], c[3]) for c in chunk])
    return V.eval_R1(xi, ns, bt)


def r2_eval(chunk):
    return V.eval_R2(np.array(chunk), bt)


GSUM = V.gamma(len(X) + 40) + 1e-12      # reduction over bonds (any order) + relative rounding of weights
absPos, absNeg, absAbs2 = np.abs(Mpos), np.abs(Mneg), np.abs(Mabs2)
ABS = {id(Mpos): absPos, id(Mneg): absNeg, id(Mabs2): absAbs2}


def wsum(terms):
    """sum_n w_n M_n (w_n >= 0) as a 3x3 matrix, and an entrywise bound on its floating-point error."""
    s = sum(w @ Mx for w, Mx in terms)
    a = sum(w @ ABS[id(Mx)] for w, Mx in terms)
    return mat(s), GSUM * a.max() * 1.01


def finish_req(E, errE, T):
    """req = E + T enlarged so that it dominates the exactly evaluated bound (6x6 entrywise err -> 6 err I)."""
    req = IFAC * E + T
    return req + 6 * (errE + 4 * V.U64 * np.abs(req).max()) * np.eye(6)


def r1_bounds(cell):
    face, xl, xu, al, au, bl, bu = cell
    oth = [d for d in range(3) if d != face]
    corners = np.array([nvec(face, a, b) for a in (al, au) for b in (bl, bu)])
    nu = np.abs(corners @ X.T).max(0)                 # max |n.X| over the cell (convex -> corners)
    nu = nu * (1 + 1e-14) + np.sqrt(3) * bt['r'] * 4e-15   # upper bound for the true X (float X, parameter box)
    big = (xu * nu > np.pi / 2)                       # np.pi/2 < pi/2, so this errs towards big=True (safe)
    fp = np.where(big, 1 / 12, 0.0)
    e3 = eps * nu ** 3 / 3
    # xi-direction
    w1 = np.where(eps > 0, 1.0, 0.0); w0 = 1 - w1
    Wxi = (wsum([(nu ** 4 * fp, Mpos), (nu ** 4 / 12, Mneg), (e3, Mabs2)]),
           wsum([(nu ** 2 * (w1 + w0 * big), Mneg), (nu ** 2 * (w0 + w1 * big), Mpos), (e3, Mabs2)]))
    Ws = []
    for d in oth:
        xa2 = X[:, d] ** 2
        cuo = eps * xu * xa2 * np.minimum(1.0, xu * nu)
        Ws.append((wsum([(xa2, Mpos), (xa2 * big, Mneg), (cuo, Mabs2)]),
                   wsum([(xu ** 2 * xa2 * (w1 + w0 * big), Mneg), (xu ** 2 * xa2 * (w0 + w1 * big), Mpos),
                         (cuo, Mabs2)])))
    h = (xu - xl, au - al, bu - bl)
    contrib = [h[0] ** 2 * max(lmax(Wxi[0][0]), lmax(Wxi[1][0])) / 8] + \
              [h[1 + t] ** 2 * max(lmax(Ws[t][0][0]), lmax(Ws[t][1][0])) / 8 for t in range(2)]
    E = np.zeros((6, 6)); errE = 0.0
    for hh, W in zip(h, [Wxi] + Ws):
        E[:3, :3] += hh ** 2 / 8 * W[0][0]; E[3:, 3:] += hh ** 2 / 8 * W[1][0]
        errE += hh ** 2 / 8 * max(W[0][1], W[1][1])
    n2 = 1 + max(al * al, au * au) + max(bl * bl, bu * bu)
    T = np.diag([tc['b1'] * n2] * 3 + [tc['b2']] * 3)
    return finish_req(E, errE, T), contrib


def r1_vertices(cell):
    face, xl, xu, al, au, bl, bu = cell
    return [(face, x, a, b) for x in (xl, xu) for a in (al, au) for b in (bl, bu)]


def r1_split(cell, contrib):
    face, xl, xu, al, au, bl, bu = cell
    m = max(contrib)
    sx, sa, sb = (contrib[0] >= 0.3 * m, contrib[1] >= 0.3 * m, contrib[2] >= 0.3 * m)
    xs = [(xl, (xl + xu) / 2), ((xl + xu) / 2, xu)] if sx else [(xl, xu)]
    as_ = [(al, (al + au) / 2), ((al + au) / 2, au)] if sa else [(al, au)]
    bs = [(bl, (bl + bu) / 2), ((bl + bu) / 2, bu)] if sb else [(bl, bu)]
    return [(face, x[0], x[1], a[0], a[1], b[0], b[1]) for x in xs for a in as_ for b in bs]


# ------------------------------------------------------------------ R2 (Cartesian, unscaled)
WR2 = [wsum([(X[:, a] ** 2, Mabs2)]) for a in range(3)]


def r2_bounds(cell):
    lo, hi = cell
    h = [hi[a] - lo[a] for a in range(3)]
    E3 = sum(h[a] ** 2 / 8 * WR2[a][0] for a in range(3))
    errE = sum(h[a] ** 2 / 8 * WR2[a][1] for a in range(3))
    E = np.zeros((6, 6)); E[:3, :3] = E3; E[3:, 3:] = E3
    contrib = [h[a] ** 2 * lmax(WR2[a][0]) / 8 for a in range(3)]
    return finish_req(E, errE, tc['crude'] * np.eye(6)), contrib


def r2_vertices(cell):
    lo, hi = cell
    return [(x, y, z) for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])]


def r2_split(cell, contrib):
    lo, hi = cell
    m = max(contrib)
    rng = []
    for a in range(3):
        if contrib[a] >= 0.3 * m:
            mid = (lo[a] + hi[a]) / 2
            rng.append([(lo[a], mid), (mid, hi[a])])
        else:
            rng.append([(lo[a], hi[a])])
    return [((x[0], y[0], z[0]), (x[1], y[1], z[1])) for x in rng[0] for y in rng[1] for z in rng[2]]


def inside_r1(cell):
    lo, hi = cell
    return all(-XI0 <= lo[a] and hi[a] <= XI0 for a in range(3))


# ------------------------------------------------------------------ adaptive driver
def run_region(name, cells, bounds, verts, split, evaluate, pool):
    cache = {}
    final = []          # (cell, req)
    depth = 0
    nfail = 0
    failed = []
    while cells:
        need = sorted({v for c in cells for v in verts(c) if v not in cache})
        chunks = [need[s:s + 48] for s in range(0, len(need), 48)]
        for ch, (D, rad) in zip(chunks, pool.map(evaluate, chunks)):
            for v, Dm, r in zip(ch, D, rad):
                cache[v] = (Dm, r)
        nxt = []
        for c in cells:
            req, contrib = bounds(c)
            vs = verts(c)
            Ds = np.array([cache[v][0] for v in vs]); rs = np.array([cache[v][1] for v in vs])
            lm = V.lam_min(Ds - req[None])
            if (lm > 6 * rs + 1e-9).all():
                final.append((c, req))
            elif depth < MAXDEPTH:
                nxt.extend(split(c, contrib))
            else:
                nfail += 1
                failed.append(c)
                if nfail <= 5:
                    log(name, 'FAILED cell at max depth', c, 'lam', lm.min())
        log(name, 'depth', depth, 'cells', len(cells), 'passed so far', len(final), 'vertices', len(cache))
        cells = nxt; depth += 1
    if failed and name == 'R1':
        # which failed cells have a vertex whose matrix is already indefinite before any deduction?
        raw = [min(V.lam_min(cache[v][0]) for v in verts(c)) for c in failed]
        log('R1 failed cells: %d; with xi_lo = 0: %d; with an indefinite vertex matrix (no deductions): %d; '
            'failing only after the interpolation/tail deductions: %d'
            % (len(failed), sum(c[1] == 0 for c in failed), sum(r < 0 for r in raw), sum(r >= 0 for r in raw)))
    return final, cache, nfail


def exact_check(final, verts, cache):
    bad = 0; n = 0; minm = np.inf
    for c, req in final:
        for v in verts(c):
            Dm, r = cache[v]
            n += 1
            if not V.exact_pd(Dm, req, r):
                bad += 1
    return n, bad


if __name__ == '__main__':
    okz, lz = zero_mode()
    with Pool(NPROC) as pool:
        # R1: faces x,y,z (with inversion), n in [-1,1]^2 (step 1/4), xi in [0, XI0] (4 steps)
        cells = []
        g = [-1 + 0.25 * t for t in range(9)]
        xs = [XI0 * t / 4 for t in range(5)]
        for f in FACES:
            for ia in range(8):
                for ib in range(8):
                    for ix in range(4):
                        cells.append((f, xs[ix], xs[ix + 1], g[ia], g[ia + 1], g[ib], g[ib + 1]))
        f1, c1, nf1 = run_region('R1', cells, r1_bounds, r1_vertices, r1_split, r1_eval, pool)
        n1, b1 = exact_check(f1, r1_vertices, c1)
        log('R1 done: cells %d, vertices %d, exact (cell,vertex) tests %d, failed exact %d, failed cells %d'
            % (len(f1), len(c1), n1, b1, nf1))
        lam1 = V.lam_min(np.array([d for d, _ in c1.values()]))
        log('R1 exploratory (float): min over vertices of lam_min(D~) without deductions = %.4f' % lam1.min())
        # R2: box [-3.25,3.25]x[-3.75,3.75]x[0,2], step 1/4, minus cells inside the R1 cube
        cells = []
        for ix in range(26):
            for iy in range(30):
                for iz in range(8):
                    lo = (-3.25 + 0.25 * ix, -3.75 + 0.25 * iy, 0.25 * iz)
                    hi = (lo[0] + 0.25, lo[1] + 0.25, lo[2] + 0.25)
                    if not inside_r1((lo, hi)):
                        cells.append((lo, hi))
        f2, c2, nf2 = run_region('R2', cells, r2_bounds, r2_vertices, r2_split, r2_eval, pool)
        f2 = [x for x in f2]
        n2, b2 = exact_check(f2, r2_vertices, c2)
        log('R2 done: cells %d, vertices %d, exact tests %d, failed exact %d, failed cells %d'
            % (len(f2), len(c2), n2, b2, nf2))
    # coverage sanity: R2 volume + R1 cube volume == box volume (cells inside R1 were never split)
    vol2 = sum(np.prod(np.array(c[1]) - np.array(c[0])) for c, _ in f2)
    vol1 = (2 * XI0) ** 2 * XI0
    log('volume check: R2 %.10f + R1 cube %.10f = %.10f (box %.10f)' % (vol2, vol1, vol2 + vol1, 6.5 * 7.5 * 2))
    allok = okz and b1 == 0 and b2 == 0 and nf1 == 0 and nf2 == 0
    log('RESULT', BR, 'c0=%g' % C0, 'IFAC=%g' % IFAC, 'CERTIFIED' if allok else 'NOT CERTIFIED')
