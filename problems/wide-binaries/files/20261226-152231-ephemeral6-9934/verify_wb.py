"""Independent re-derivation for three wide-binaries records (projection-only u = v_perp / sqrt(GM/s)).

Written from scratch (does not import or reuse the original attachments).
Model: noise-free Newtonian two-body orbit; isotropic line of sight relative to the orbit;
time-uniform phase (mean anomaly uniform). Units a = GM = 1 unless stated.
Usage: python verify_wb.py [scale]   (scale multiplies sample sizes; default 1)
"""
import sys
import numpy as np
from scipy import integrate

SCALE = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
SQ2 = np.sqrt(2.0)


def kepler_E(M, e):
    # f(E)=E-e sinE-M is monotone; root lies in [M-e, M+e]: bisection then 2 Newton steps
    lo, hi = M - e, M + e
    for _ in range(56):
        mid = 0.5 * (lo + hi)
        pos = (mid - e * np.sin(mid) - M) > 0
        hi = np.where(pos, mid, hi); lo = np.where(pos, lo, mid)
    E = 0.5 * (lo + hi)
    for _ in range(2):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    assert np.max(np.abs(E - e * np.sin(E) - M)) < 1e-10
    return E


def isotropic(n, rng):
    z = rng.uniform(-1, 1, n)
    ph = rng.uniform(0, 2 * np.pi, n)
    r = np.sqrt(1 - z * z)
    return np.stack([r * np.cos(ph), r * np.sin(ph), z], axis=1)


def draw(n, e, rng, phase="time"):
    """Return g = s/a, u, R = r/a for orbits with eccentricities e (array)."""
    if phase == "time":
        M = rng.uniform(0, 2 * np.pi, n)
        E = kepler_E(M, e)
        R = 1 - e * np.cos(E)
        q = np.sqrt(1 - e * e)
        x, y = np.cos(E) - e, q * np.sin(E)
        vx, vy = -np.sin(E) / R, q * np.cos(E) / R
    else:  # true anomaly uniform (negative control)
        f = rng.uniform(0, 2 * np.pi, n)
        p = 1 - e * e
        rr = p / (1 + e * np.cos(f))
        R = rr
        x, y = rr * np.cos(f), rr * np.sin(f)
        vx, vy = -np.sin(f) / np.sqrt(p), (e + np.cos(f)) / np.sqrt(p)
    nhat = isotropic(n, rng)
    rn = x * nhat[:, 0] + y * nhat[:, 1]
    vn = vx * nhat[:, 0] + vy * nhat[:, 1]
    s = np.sqrt(np.maximum(x * x + y * y - rn * rn, 0))
    vp = np.sqrt(np.maximum(vx * vx + vy * vy - vn * vn, 0))
    # energy check: v^2 = 2/r - 1
    assert np.max(np.abs(vx * vx + vy * vy - (2 / np.hypot(x, y) - 1))) < 1e-8
    return s, vp * np.sqrt(s), R


def ecc(kind, n, rng, alpha=None):
    U = rng.uniform(0, 1, n)
    if kind == "circ":
        return np.zeros(n)
    if kind == "thermal":            # full thermal f(e)=2e on [0,1)
        return np.sqrt(U) * (1 - 1e-12)
    if kind == "thermal999":         # renormalised on [0,0.999]
        return 0.999 * np.sqrt(U)
    if kind == "uniform999":
        return 0.999 * U
    if kind == "alpha999":
        return 0.999 * U ** (1.0 / (1.0 + alpha))
    raise ValueError(kind)


def wquant(x, w, qs):
    o = np.argsort(x)
    c = np.cumsum(w[o]); c /= c[-1]
    return np.interp(qs, c, x[o])


def stats(u, w=None):
    if w is None:
        w = np.ones_like(u)
    q = wquant(u, w, [0.16, 0.5, 0.84, 0.95])
    W = w.sum()
    return dict(q16=q[0], q50=q[1], q84=q[2], q95=q[3],
                f1=w[u > 1].sum() / W, f12=w[u > 1.2].sum() / W, umax=u.max())


def fmt(d):
    return "med=%.4f q16=%.4f q84=%.4f q95=%.4f f(u>1)=%.5f f(u>1.2)=%.5f max=%.4f" % (
        d["q50"], d["q16"], d["q84"], d["q95"], d["f1"], d["f12"], d["umax"])


# ---------------------------------------------------------------- Part A: 2d28
def part_A():
    print("== Part A (record 2d28): unit chain + projection-only distributions ==")
    rng = np.random.default_rng(1001)
    GM_sun = 1.32712440018e20; AU = 1.495978707e11; PC = AU * 648000 / np.pi
    YR = 365.25 * 86400
    n = 1000
    Msun = rng.uniform(0.2, 3.0, n); a_au = 10 ** rng.uniform(2, 5, n); d_pc = rng.uniform(10, 300, n)
    phi = rng.uniform(0, 2 * np.pi, n)
    a_m = a_au * AU
    vcirc = np.sqrt(GM_sun * Msun / a_m)                 # m/s
    # face-on: orbit in sky plane (x,y), z along LOS
    rx, ry = a_m * np.cos(phi), a_m * np.sin(phi)
    vx, vy = -vcirc * np.sin(phi), vcirc * np.cos(phi)
    d_m = d_pc * PC
    # "observables": position offset (arcsec), proper-motion difference (mas/yr)
    dra = rx / d_m * 206264.80624709636; ddec = ry / d_m * 206264.80624709636
    pmra = vx / d_m * YR * 206264806.24709636; pmdec = vy / d_m * YR * 206264806.24709636

    def invert(dist_pc, Mest):
        s_au = np.hypot(dra, ddec) * dist_pc              # arcsec * pc = au
        vperp_kms = 4.740470463533348 * np.hypot(pmra, pmdec) / 1000 * dist_pc
        vc_kms = np.sqrt(GM_sun * Mest / (s_au * AU)) / 1000
        return s_au, vperp_kms / vc_kms
    s_au, u = invert(d_pc, Msun)
    print("A face-on circ: max|u-1|=%.2e max|s/a-1|=%.2e" % (np.abs(u - 1).max(), np.abs(s_au / a_au - 1).max()))
    _, u4 = invert(d_pc, 4 * Msun)
    print("B mass x4: max|u-0.5|=%.2e" % np.abs(u4 - 0.5).max())
    _, ud = invert(1.1 * d_pc, Msun)
    print("B' distance x1.1: mean u=%.6f expect %.6f" % (ud.mean(), 1.1 ** 1.5))

    # analytic circular grid (own derivation): s^2=1-sin^2 i sin^2 phi, vp^2=1-sin^2 i cos^2 phi
    m = 2000
    ci = (np.arange(m) + 0.5) / m * 2 - 1
    ph = (np.arange(m) + 0.5) / m * 2 * np.pi
    CI, PH = np.meshgrid(ci, ph)
    s2i = 1 - CI ** 2
    ug = np.sqrt(1 - s2i * np.cos(PH) ** 2) * (1 - s2i * np.sin(PH) ** 2) ** 0.25
    print("circ analytic grid %dx%d: %s" % (m, m, fmt(stats(ug.ravel()))))

    N = int(1e6 * SCALE)
    for seed in (11, 12, 13):
        rng = np.random.default_rng(seed)
        out = []
        for kind, ph in (("circ", "time"), ("thermal999", "time"), ("thermal", "time"),
                         ("uniform999", "time"), ("thermal999", "true")):
            e = ecc(kind, N, rng)
            g, u, R = draw(N, e, rng, ph)
            print("seed %d %-11s phase=%-4s %s" % (seed, kind, ph, fmt(stats(u))))
            assert u.max() < SQ2


# ---------------------------------------------------------------- Part B: 6d11
def part_B():
    print("== Part B (record 6d11): binned-by-s vs weighted prediction ==")
    N = int(4e6 * SCALE)
    gammas = (-0.5, -1.0, -1.5, -2.0)
    for kind in ("circ", "thermal999", "alpha999"):
        rng = np.random.default_rng(2002)
        e = ecc(kind, N, rng, alpha=1.32)
        g, u, R = draw(N, e, rng)
        # independent direct population: log10 a ~ U(1,7), weight a^(gamma+1) -> p(a) ~ a^gamma
        e2 = ecc(kind, N, rng, alpha=1.32)
        g2, u2, _ = draw(N, e2, rng)
        la = rng.uniform(1, 7, N)
        ls = la + np.log10(np.maximum(g2, 1e-300))
        for gm in gammas:
            w = g ** (-(1 + gm))
            pred = stats(u, w)
            print("%-10s gamma=%5.2f PRED   %s" % (kind, gm, fmt(pred)))
            wa = 10 ** (la * (gm + 1))
            for lo, hi in ((2.5, 3.0), (3.5, 4.0), (4.5, 5.0), (6.5, 7.0)):
                sel = (ls >= lo) & (ls < hi)
                d = stats(u2[sel], wa[sel])
                print("%-10s gamma=%5.2f s[%.1f,%.1f) %s  dmed=%+.4f" % (kind, gm, lo, hi, fmt(d), d["q50"] - pred["q50"]))
            if kind == "circ":
                s1 = ((ls >= 2.5) & (ls < 3.0)); s2 = ((ls >= 3.5) & (ls < 4.0))
                print("   count ratio [3.5,4)/[2.5,3) = %.4f  expect 10^(g+1)=%.4f" % (wa[s2].sum() / wa[s1].sum(), 10 ** (gm + 1)))

    # Part 2: Hwang et al. 2022 alpha(w) injected as function of log10 a
    print("-- Hwang alpha(log a) injection --")
    rng = np.random.default_rng(2003)
    Nh = int(1.6e7 * SCALE)
    chunks = 8
    res = {}
    for gm in (-1.0, -1.5):
        acc = {k: ([], []) for k in ("in", "out")}
        for c in range(chunks):
            n = Nh // chunks
            la = rng.uniform(0.5, 7, n)
            al = 1.25 * np.tanh((la - 1.87) / 0.88) + 0.12
            al = np.where(la < 1.78, 0.0, al)
            e = 0.999 * rng.uniform(0, 1, n) ** (1 / (1 + al))
            g, u, _ = draw(n, e, rng)
            ls = la + np.log10(g)
            wa = 10 ** (la * (gm + 1))
            for key, (lo, hi) in (("in", (2, 3)), ("out", (3.5, 4.5))):
                sel = (ls >= lo) & (ls < hi)
                acc[key][0].append(u[sel]); acc[key][1].append(wa[sel])
        for key in ("in", "out"):
            uu = np.concatenate(acc[key][0]); ww = np.concatenate(acc[key][1])
            res[(gm, key)] = stats(uu, ww)
            print("gamma=%.1f bin %-3s %s" % (gm, key, fmt(res[(gm, key)])))
        print("gamma=%.1f median ratio out/in = %.4f ; f(u>1.2) ratio = %.4f ; f(u>1) ratio = %.4f" % (
            gm, res[(gm, 'out')]['q50'] / res[(gm, 'in')]['q50'], res[(gm, 'out')]['f12'] / res[(gm, 'in')]['f12'],
            res[(gm, 'out')]['f1'] / res[(gm, 'in')]['f1']))


# ---------------------------------------------------------------- Part C: wide-cutoff
def K(t):
    if t >= 2:
        return 0.0
    # substitution S = cos(theta) region: integrand singular at S=1 (1/sqrt(1-S^2)) -> S = sin(phi)
    lo = np.arcsin(min(t / 2, 1.0))
    f = lambda p: np.sqrt(max(2 * np.sin(p) - t, 0)) / np.sin(p) ** 2
    v, _ = integrate.quad(f, lo, np.pi / 2, limit=200, epsabs=1e-13, epsrel=1e-11)
    return 2 / np.pi * v


def part_C():
    print("== Part C (record wide-cutoff): truncation at a_max, full thermal e ==")
    gammas = (-0.5, -1.0, -1.5, -2.0)
    thr = (1.0, 1.2)
    # MC: accumulate weights in fine g bins
    nb = 20000
    edges = np.linspace(0, 2, nb + 1)
    H = {(gm, k): np.zeros(nb) for gm in gammas for k in ("all", 1.0, 1.2)}
    Hm = {gm: np.zeros((400, 1500)) for gm in (-0.5,)}  # coarse 2D hist for median
    rng = np.random.default_rng(3003)
    Ntot = int(6.4e7 * SCALE); chunk = 4_000_000
    done = 0
    gmin_all = 1
    while done < Ntot:
        n = min(chunk, Ntot - done)
        e = ecc("thermal", n, rng)
        g, u, R = draw(n, e, rng)
        assert np.all(u * u <= 2 - g + 1e-9)    # vis-viva bound u^2 <= 2S-g <= 2-g
        idx = np.minimum((g / 2 * nb).astype(np.int64), nb - 1)
        for gm in gammas:
            w = g ** (-(1 + gm))
            H[(gm, "all")] += np.bincount(idx, w, nb)
            for t in thr:
                H[(gm, t)] += np.bincount(idx, w * (u > t), nb)
        w = g ** (-0.5)
        gi = np.minimum((g / 2 * 400).astype(np.int64), 399)
        ui = np.minimum((u / 1.5 * 1500).astype(np.int64), 1499)
        Hm[-0.5] += np.bincount(gi * 1500 + ui, w, 400 * 1500).reshape(400, 1500)
        done += n
    print("MC N=%d full thermal (seed 3003)" % Ntot)
    xs_report = {}
    for gm in gammas:
        A = np.cumsum(H[(gm, "all")][::-1])[::-1]
        for t in thr:
            B = np.cumsum(H[(gm, t)][::-1])[::-1]
            T = B / A
            r = T / T[0] - 1
            # restrict peak search to x < 0.3
            j = np.argmax(r[: nb // 2])
            # crossing back below 0 after the peak
            k = j + np.argmax(r[j:] < 0)
            # statistical error of relative rise at peak via batch-free estimate: binomial-ish
            print("gamma=%5.2f thr=%.1f  T0=%.6f  peak x~%.4f rel.rise=%.3e  return x~%.4f  T(0.5)=%.5f  zero for x>=%.4f" % (
                gm, t, T[0], edges[j], r[j], edges[k], T[int(0.5 / 2 * nb)],
                edges[np.argmax(B == 0)] if np.any(B == 0) else float('nan')))
            xs_report[(gm, t)] = (T[0], edges[j], r[j])
    # median vs x for gamma=-0.5 (coarse)
    M2 = Hm[-0.5]
    cum = np.cumsum(M2[::-1], axis=0)[::-1]
    uc = (np.arange(1500) + 0.5) / 1500 * 1.5
    meds = []
    for j in range(0, 300):
        row = np.cumsum(cum[j]); row /= row[-1]
        meds.append(np.interp(0.5, row, uc))
    meds = np.array(meds)
    print("gamma=-0.5 median: x=0 %.4f ; max over x<1.5 %.4f at x=%.3f (rel +%.2f%%)" % (
        meds[0], meds.max(), np.argmax(meds) * 2 / 400, (meds.max() / meds[0] - 1) * 100))

    # semi-analytic formula of the record, evaluated by quadrature
    print("-- record's single-integral formula T_d(x) by scipy quad --")
    gg = np.concatenate([np.linspace(1e-6, 0.02, 400), np.linspace(0.02, 2, 2000)[1:]])
    Kv = np.array([K(t) for t in gg])
    Kd = {d: np.array([K(t + d) for t in gg]) for d in (1.0, 1.44)}

    def T_of(x, gm, d):
        # integrate on grid with trapezoid restricted to g>=x
        m = gg >= x
        num = np.trapezoid(gg[m] ** (0.5 - gm) * Kd[d][m], gg[m])
        den = np.trapezoid(gg[m] ** (0.5 - gm) * Kv[m], gg[m])
        return num / den
    for gm in gammas:
        for t, d in ((1.0, 1.0), (1.2, 1.44)):
            T0 = T_of(0, gm, d)
            xs = np.linspace(0, 0.12, 241)
            Ts = np.array([T_of(x, gm, d) for x in xs])
            j = np.argmax(Ts)
            print("gamma=%5.2f thr=%.1f  quad T0=%.6f peak x~%.4f rel.rise=%.3e  MC T0=%.6f" % (
                gm, t, T0, xs[j], Ts[j] / T0 - 1, xs_report[(gm, t)][0]))
    # K(g+d)/K(g) vs MC at a few g
    print("-- conditional P(u>1 | g) : formula vs MC --")
    A = H[(-1.0, "all")]; B = H[(-1.0, 1.0)]
    for g0 in (0.05, 0.2, 0.5, 0.8):
        j = int(g0 / 2 * nb); sl = slice(j - 50, j + 50)
        print("g=%.2f  K(g+1)/K(g)=%.5f  MC=%.5f" % (g0, K(g0 + 1) / K(g0), B[sl].sum() / A[sl].sum()))


if __name__ == "__main__":
    part_A()
    part_B()
    part_C()
