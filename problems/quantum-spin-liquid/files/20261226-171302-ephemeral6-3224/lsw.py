"""Linear spin-wave (O(S)) sublattice magnetization for the J1-J2 square lattice.
Conventions: H = J1 sum_NN Si.Sj + J2 sum_NNN Si.Sj, each pair once, J1=1, g=J2/J1.
Neel Q=(pi,pi):      A = 4S[1 - g(1 - cx cy)],  B = 4S (cx+cy)/2
Collinear Q=(pi,0):  A = 2S[2g + cy],          B = 2S cx (1 + 2g cy)
m = S - (<A/w> - 1)/2,  w = sqrt(A^2-B^2),  E/N = Ecl + <w - A>/2,
Ecl = -2S^2(1-g) (Neel), -2 g S^2 (collinear).  <.> = Brillouin-zone average.
"""
import numpy as np
from scipy import integrate

def AB(state, g, kx, ky, S=0.5):
    cx, cy = np.cos(kx), np.cos(ky)
    if state == "neel":
        return 4*S*(1 - g*(1 - cx*cy)), 4*S*(cx + cy)/2
    if state == "col":
        return 2*S*(2*g + cy), 2*S*cx*(1 + 2*g*cy)
    raise ValueError(state)

def ecl(state, g, S=0.5):
    return -2*S*S*(1 - g) if state == "neel" else -2*g*S*S

def integrand(state, g, kx, ky, what):
    A, B = AB(state, g, kx, ky)
    w = np.sqrt(A*A - B*B)
    return A/w if what == "r" else (w - A)

# --- method 1: [0,pi]^2 split into four (pi/2)^2 squares, Duffy map toward the corner
#     that may be singular, composite Gauss-Legendre in (u, v)
def m1(state, g, what="r", n=40, pieces=4):
    h = np.pi/2
    x, w = np.polynomial.legendre.leggauss(n)
    edges = np.linspace(0, 1, pieces + 1)
    U = np.concatenate([(a + b)/2 + (b - a)/2*x for a, b in zip(edges[:-1], edges[1:])])
    WU = np.concatenate([(b - a)/2*w for a, b in zip(edges[:-1], edges[1:])])
    u, v = np.meshgrid(U, U, indexing="ij"); wu = np.outer(WU, WU)
    tot = 0.0
    for c in [(0, 0), (np.pi, 0), (0, np.pi), (np.pi, np.pi)]:
        sx = 1 if c[0] == 0 else -1; sy = 1 if c[1] == 0 else -1
        for swap in (False, True):
            p, q = h*u, h*u*v
            if swap: p, q = q, p
            f = integrand(state, g, c[0] + sx*p, c[1] + sy*q, what)
            tot += np.sum(wu*f*h*h*u)
    return tot/np.pi**2

# --- method 2: scipy dblquad on the same Duffy-mapped pieces
def m2(state, g, what="r", tol=1e-12):
    h = np.pi/2; tot = 0.0
    for c in [(0, 0), (np.pi, 0), (0, np.pi), (np.pi, np.pi)]:
        sx = 1 if c[0] == 0 else -1; sy = 1 if c[1] == 0 else -1
        for swap in (False, True):
            def f(v, u):
                p, q = h*u, h*u*v
                if swap: p, q = q, p
                return integrand(state, g, c[0] + sx*p, c[1] + sy*q, what)*h*h*u
            tot += integrate.dblquad(f, 0, 1, 0, 1, epsabs=tol, epsrel=tol)[0]
    return tot/np.pi**2

# --- method 3: plain midpoint grid on the full BZ, no symmetry, Richardson in 1/N
def m3(state, g, what="r", N=2000):
    k = -np.pi + (np.arange(N) + 0.5)*2*np.pi/N
    out = 0.0
    for row in np.array_split(np.arange(N), 8):
        kx, ky = np.meshgrid(k[row], k, indexing="ij")
        out += integrand(state, g, kx, ky, what).sum()
    return out/N/N

def mag(avg, S=0.5):
    return S - (avg - 1)/2
