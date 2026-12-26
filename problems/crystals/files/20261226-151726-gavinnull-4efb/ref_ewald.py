"""Independent location of the two-parameter HCP stationary point (Ewald / Terras splitting).

V(r) = r^-12 - 2 r^-6, each unordered pair once.  Lattice: P = (a e1, a e2, 2h ez), B offset
d1 = (a/2, sqrt(3)a/6, h).  S_p = sum over all nonzero bonds from one atom of |X|^(-2p).
E(a,h) = (S_6 - 2 S_3)/2 per atom.  High precision (mpmath, 45 digits), not interval arithmetic.
"""
import mpmath as mp

mp.mp.dps = 45
T0 = mp.mpf(1)  # splitting parameter


def lattice(a, h):
    s3 = mp.sqrt(3)
    P = mp.matrix([[a, a / 2, 0], [0, a * s3 / 2, 0], [0, 0, 2 * h]])
    d1 = mp.matrix([a / 2, a * s3 / 6, h])
    return P, d1


def S(p, a, h, nr=7, ng=7):
    P, d1 = lattice(a, h)
    Pinv_T = (P ** -1).T
    v = mp.det(P)
    pref = mp.pi ** p / mp.gamma(p)
    real = mp.mpf(0)
    for l1 in range(-nr, nr + 1):
        for l2 in range(-nr, nr + 1):
            for l3 in range(-nr // 2 - 1, nr // 2 + 2):
                L = P * mp.matrix([l1, l2, l3])
                for c in (0, 1):
                    X = L + (d1 if c else mp.matrix([0, 0, 0]))
                    r2 = X[0] ** 2 + X[1] ** 2 + X[2] ** 2
                    if r2 == 0:
                        continue
                    if r2 > 40:
                        continue
                    real += mp.gammainc(p, mp.pi * T0 * r2) / r2 ** p
    # reciprocal part, for the two offsets c=0 (minus origin) and c=d1
    rec = mp.mpf(0)
    for m1 in range(-ng, ng + 1):
        for m2 in range(-ng, ng + 1):
            for m3 in range(-ng, ng + 1):
                G = Pinv_T * mp.matrix([m1, m2, m3])
                g2 = G[0] ** 2 + G[1] ** 2 + G[2] ** 2
                phase = 1 + mp.cos(2 * mp.pi * (G[0] * d1[0] + G[1] * d1[1] + G[2] * d1[2]))
                if g2 == 0:
                    rec += phase * T0 ** (p - mp.mpf(3) / 2) / (p - mp.mpf(3) / 2)
                    continue
                if g2 > 40:
                    continue
                x = mp.pi * g2
                rec += phase * x ** (p - mp.mpf(3) / 2) * mp.gammainc(mp.mpf(3) / 2 - p, x / T0)
    rec = rec / v - T0 ** p / p
    return real / mp.gamma(p) + pref * rec


def energy(a, h):
    return (S(6, a, h) - 2 * S(3, a, h)) / 2


if __name__ == "__main__":
    a0 = mp.mpf("0.971273859360120079")
    h0 = mp.mpf("0.792930158304216437")
    # sanity: compare truncated direct sum for S_6 (fast converging)
    E0 = energy(a0, h0)
    print("E(a0,h0) =", mp.nstr(E0, 30))
    da = lambda a, h: mp.diff(lambda x: energy(x, h), a)
    gA = mp.diff(lambda x: energy(x, h0), a0)
    gH = mp.diff(lambda y: energy(a0, y), h0)
    print("dE/da =", mp.nstr(gA, 6), " dE/dh =", mp.nstr(gH, 6))
    Haa = mp.diff(lambda x: energy(x, h0), a0, 2)
    Hhh = mp.diff(lambda y: energy(a0, y), h0, 2)
    Hah = mp.diff(lambda x, y: energy(x, y), (a0, h0), (1, 1))
    Hm = mp.matrix([[Haa, Hah], [Hah, Hhh]])
    step = -(Hm ** -1) * mp.matrix([gA, gH])
    print("Hessian =", mp.nstr(Haa, 10), mp.nstr(Hah, 10), mp.nstr(Hhh, 10))
    print("Newton step to stationary point: da =", mp.nstr(step[0], 6), " dh =", mp.nstr(step[1], 6))
    a1, h1 = a0 + step[0], h0 + step[1]
    E1 = energy(a1, h1)
    print("a* =", mp.nstr(a1, 25), " h* =", mp.nstr(h1, 25))
    print("e* =", mp.nstr(E1, 25), " -2e* =", mp.nstr(-2 * E1, 15))
    print("S6 =", mp.nstr(S(6, a1, h1), 25), " S3 =", mp.nstr(S(3, a1, h1), 25))
