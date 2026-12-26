"""Independent check of benchmark point 2 in D'Eramo & Schmitz, PRR 1, 013010 (2019),
arXiv:1904.07870v3: m=10 GeV, Gamma=10 eV, phi_ini=1e18 GeV.
Quoted: 5.4e4 <~ T/GeV <~ 1.7e8, D ~ 7.9e-2, 1.6e-3 <~ f/Hz <~ 4.9e-1.
Assumption: constant g* = g*s = 106.75 above 1e4 GeV (paper uses tabulated g*(T)).
Requires numpy, scipy."""
import math, sys
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.special import gamma as G

MPL = 2.44e18; T0 = 2.72548 * 8.617333262e-14  # GeV
g, gs0, grho0 = 106.75, 3.91, 3.36
h2OmR, f0h = 4.2e-5, 5.2e-19
b = G(1.25) / G(1.5)

def closed(m, Gam, phi, c=1.07, d=0.80, aSD=2/3, aRD=2/3, gg=g, M=MPL, two=2.0):
    TSD = b**2 / aSD**1.5 * (5 / (36 * math.pi**2 * gg))**0.25 * (phi / M)**2 * (m * M)**0.5
    TRD = (aRD / c)**0.5 * (90 / (two * math.pi**2 * gg))**0.25 * (Gam * M)**0.5
    eta = 18 * aSD**3 * aRD / (b**4 * c) * Gam / m * (M / phi)**4
    D = math.exp(c / 3) * d * eta**(1 / 6)  # g ratios = 1 for constant g
    fRD = f0h * d * (gs0 / gg)**(1 / 3) * (gg / grho0)**0.5 * (h2OmR / 0.5)**0.5 * TRD / T0
    fSD = (math.exp(c) / eta)**(1 / 3) * fRD
    return dict(TRD=TRD, TSD=TSD, eta=eta, D=D, fRD=fRD, fSD=fSD)

def c_analytic():
    # equality rho_R = rho_phi for a ~ t^(2/3), rho_phi a^3 ~ e^{-x}: gammainc(5/3,x) = x^(2/3) e^{-x}
    f = lambda x: quad(lambda y: y**(2/3) * math.exp(-y), 0, x)[0] - x**(2/3) * math.exp(-x)
    return brentq(f, 0.1, 5)

def numeric(m=10.0, Gam=1e-8, phi=1e18, tau_sw=3000.0):
    eps = phi / MPL; gm = Gam / m
    # phase 1: full Klein-Gordon, units: time 1/m, energy m^2 phi^2, field phi_ini
    Hi = 1e3
    rR_i = 3 * Hi**2 / eps**2           # radiation-dominated start, rho_phi = 1/2
    def rhs1(t, y):
        p, v, N, lr = y
        rR = math.exp(lr); rp = 0.5 * v * v + 0.5 * p * p
        H = math.sqrt(eps**2 * (rp + rR) / 3)
        return [v, -(3 * H + gm) * v - p, H, -4 * H + gm * v * v / rR]
    t_i = 1 / (2 * Hi)
    s1 = solve_ivp(rhs1, [t_i, tau_sw], [1.0, 0.0, 0.0, math.log(rR_i)], rtol=1e-10, atol=1e-12,
                   dense_output=True, max_step=0.05)
    p, v, N, lr = s1.y[:, -1]
    rp_sw = 0.5 * v * v + 0.5 * p * p
    # early equality on a fine grid (cycle-averaged rho_phi is close to instantaneous total energy)
    tt = np.linspace(t_i, tau_sw, 400000); Y = s1.sol(tt)
    rp = 0.5 * Y[1]**2 + 0.5 * Y[0]**2; rR = np.exp(Y[3])
    i = np.argmax(rp > rR)
    early = dict(t=tt[i], N=Y[2, i], rR=rR[i], H=math.sqrt(eps**2 * (rp[i] + rR[i]) / 3))
    # phase 2: decaying dust + radiation in N = ln a, with t as variable
    def rhs2(n, y):
        lp, lr2, t = y
        rp2, rr2 = math.exp(lp), math.exp(lr2)
        H = math.sqrt(eps**2 * (rp2 + rr2) / 3)
        return [-3 - gm / H, -4 + gm / H * rp2 / rr2, 1 / H]
    def eq_late(n, y):
        return y[0] - y[1]
    eq_late.direction = -1
    s2 = solve_ivp(rhs2, [N, N + 40], [math.log(rp_sw), lr, tau_sw], rtol=1e-11, atol=1e-12,
                   events=eq_late, dense_output=True)
    nl, yl = s2.t_events[0][-1], s2.y_events[0][-1]
    Hl = math.sqrt(eps**2 * 2 * math.exp(yl[0]) / 3)
    late = dict(t=yl[2], N=nl, rR=math.exp(yl[1]), H=Hl)
    # end state: radiation only, entropy conserved afterwards
    yend = s2.y[:, -1]; Nend = s2.t[-1]
    unit = m**2 * phi**2  # GeV^4
    T = lambda rr: (30 * rr * unit / (math.pi**2 * g))**0.25
    TSD, TRD, Tend = T(early['rR']), T(late['rR']), T(math.exp(yend[1]))
    # comoving entropy ~ a^3 T^3 (constant g); D = [S_early/S_late]^(1/3)
    Tini = T(rR_i)
    D = (1.0 * Tini) / (math.exp(Nend) * Tend)
    # today: a0/a_end = (g Tend^3 / (gs0 T0^3))^(1/3)
    lna0 = Nend + math.log((g / gs0)**(1/3) * Tend / T0)
    H0 = f0h * 2 * math.pi  # per h; f0 = H0/(2 pi)
    hz = 1 / 6.582119569e-25  # GeV -> Hz
    def freq(st):
        k = math.exp(st['N']) * st['H'] * m  # a H in GeV (a_ini = 1)
        return k / (2 * math.pi * math.exp(lna0)) * hz
    return dict(TSD=TSD, TRD=TRD, D=D, fSD=freq(early), fRD=freq(late),
                Gt_RD=gm * late['t'], Ht_RD=late['H'] * late['t'])

if __name__ == '__main__':
    print('b =', b, ' c (analytic, positive control) =', round(c_analytic(), 4))
    q = dict(TRD=5.4e4, TSD=1.7e8, D=7.9e-2, fRD=1.6e-3, fSD=4.9e-1)
    print('quoted   ', q)
    cf = closed(10, 1e-8, 1e18)
    print('closed   ', {k: f'{v:.4g}' for k, v in cf.items()})
    print('closed fRD,fSD with TRD=5.4e4:', cf['fRD'] * 5.4e4 / cf['TRD'], cf['fSD'] * 5.4e4 / cf['TRD'])
    nu = numeric()
    print('numeric  ', {k: f'{v:.4g}' for k, v in nu.items()})
    print('implied c=Gamma t_RD, alpha=H t_RD -> Eq.9 with these:',
          closed(10, 1e-8, 1e18, c=nu['Gt_RD'], aRD=nu['Ht_RD'])['TRD'])
    print('-- error injection (closed form) --')
    for lab, kw in [('non-reduced MPl 1.22e19', dict(M=1.22e19)), ('g*=10.75', dict(gg=10.75)),
                    ('drop factor 2 in Eq.9', dict(two=1.0)), ('phi_ini=1e17', None),
                    ('Gamma=10 keV', None)]:
        if lab == 'phi_ini=1e17': r = closed(10, 1e-8, 1e17)
        elif lab == 'Gamma=10 keV': r = closed(10, 1e-5, 1e18)
        else: r = closed(10, 1e-8, 1e18, **kw)
        bad = [k for k in q if abs(r[k] / q[k] - 1) > 0.10]
        print(f'{lab:26s}', {k: f'{v:.3g}' for k, v in r.items() if k in q}, 'flagged(>10%):', bad)
