"""Independent numerical check of Giesel & Vetter, Universe 7 (2021) 442, Eqs. (39)-(40), (43)-(48).

Units: hbar*omega0 = 1, so E0 = |label|^2.  Uses mpmath only (pip install mpmath).
Mittag-Leffler E_mu(z) = sum_k z^k / Gamma(mu k + 1); n-th derivative by termwise differentiation.
Laskin probability (paper Eq. 37): P_ML(n) = u^n/n! * E_mu^{(n)}(-u), u = mu |s|^{2 mu}.
Generalised states (paper Eq. 38): Poisson with mean lam = |a|^{2 mu}.
Run: python check_ml.py
"""
import mpmath as mp

mp.mp.dps = 60


def ml_deriv(mu, n, z, kmax=400):
    # d^n/dz^n sum_k z^k/Gamma(mu k+1) = sum_{k>=n} k!/(k-n)! z^(k-n)/Gamma(mu k+1)
    s = mp.mpf(0)
    for k in range(n, n + kmax):
        s += mp.rf(k - n + 1, n) * z ** (k - n) / mp.gamma(mu * k + 1)
    return s


def ml_moments(mu, s_abs, nmax=120):
    u = mu * s_abs ** (2 * mu)
    p = [u ** n / mp.factorial(n) * ml_deriv(mu, n, -u) for n in range(nmax)]
    m0 = mp.fsum(p)
    m1 = mp.fsum(n * p[n] for n in range(nmax))
    m2 = mp.fsum(n * n * p[n] for n in range(nmax))
    return m0, m1, m2


def paper_46(mu, E0):
    return mu * E0 ** mu / mp.gamma(mu + 1) + mp.mpf(1) / 2


def paper_47(mu, E0, two_pow=None):
    tp = 2 ** (2 * mu - 1) if two_pow is None else two_pow
    a = mu * E0 ** mu / mp.gamma(mu + 1)
    return 2 * a + a ** 2 * mp.sqrt(mp.pi) * mp.gamma(mu + 1) / (tp * mp.gamma(mu + mp.mpf(1) / 2)) + mp.mpf(1) / 4


def paper_48(mu, E0, two_pow=None):
    tp = 2 ** (2 * mu - 1) if two_pow is None else two_pow
    a = mu * E0 ** mu / mp.gamma(mu + 1)
    return a + a ** 2 * (mp.sqrt(mp.pi) * mp.gamma(mu + 1) / (tp * mp.gamma(mu + mp.mpf(1) / 2)) - 1)


def main():
    worst = mp.mpf(0)
    print("mu  |s|  norm  <H>num  Eq46  <H^2>num  Eq47  Var_num  Eq48  Eq48(2^{2mu} injected)")
    for mu in [mp.mpf("0.3"), mp.mpf("0.5"), mp.mpf("0.75"), mp.mpf(1)]:
        for s_abs in [mp.mpf("0.6"), mp.mpf("1.3"), mp.mpf("2.0")]:
            E0 = s_abs ** 2
            m0, m1, m2 = ml_moments(mu, s_abs)
            H = m1 + mp.mpf(1) / 2
            H2 = m2 + m1 + mp.mpf(1) / 4
            var = H2 - H ** 2
            e46, e47, e48 = paper_46(mu, E0), paper_47(mu, E0), paper_48(mu, E0)
            bad = paper_48(mu, E0, two_pow=2 ** (2 * mu))
            worst = max(worst, abs(H - e46), abs(H2 - e47), abs(var - e48), abs(m0 - 1))
            print(f"{float(mu):.2f} {float(s_abs):.1f} {float(m0):.12f} {float(H):.10f} {float(e46):.10f} "
                  f"{float(H2):.10f} {float(e47):.10f} {float(var):.10f} {float(e48):.10f} {float(bad):.10f}")
    print("max |numeric - paper| =", mp.nstr(worst, 5))
    # generalised states, Eqs. (43)-(45): Poisson with mean lam
    for mu in [0.3, 0.5, 1.0]:
        a = mp.mpf("1.3")
        lam = a ** (2 * mu)
        p = [mp.e ** (-lam) * lam ** n / mp.factorial(n) for n in range(150)]
        m1 = mp.fsum(n * p[n] for n in range(150))
        m2 = mp.fsum(n * n * p[n] for n in range(150))
        H, H2 = m1 + 0.5, m2 + m1 + 0.25
        print(f"gen mu={mu}: <H>-Eq43={mp.nstr(H-(lam+0.5),3)}  <H2>-Eq44={mp.nstr(H2-(lam**2+2*lam+0.25),3)}  "
              f"Var-Eq45={mp.nstr(H2-H**2-lam,3)}")
    # resolution-of-identity premise (Sec. 3.2): angular overlaps on [0, 2pi)
    for mu in [0.5, 0.75, 1.0]:
        vals = [abs(mp.quad(lambda ph: mp.e ** (1j * d * mu * ph), [0, 2 * mp.pi])) for d in (1, 2, 3)]
        print(f"mu={mu}: |int_0^2pi exp(i(n-m)mu phi)| for n-m=1,2,3 ->", [mp.nstr(v, 6) for v in vals])


if __name__ == "__main__":
    main()
