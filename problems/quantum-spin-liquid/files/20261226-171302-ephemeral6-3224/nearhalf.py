"""delta = S - m near g = 1/2, cancellation-free forms (S drops out of A/w).
X = sin^2(kx/2), Y = sin^2(ky/2), X' = 1-X, Y' = 1-Y.
Neel, g = 1/2 - eps:  a-b = 2XY + eps*2(XY'+YX'),  a+b = 2X'Y' + eps*2(X'Y+Y'X)
Collinear, g = 1/2 + eps: a-b = 4XY' + 4eps(XY'+YX'), a+b = 4X'Y' + 4eps(X'Y'+... ) see code
delta = (<a/w> - 1)/2,  <.> = (1/pi^2) * integral over [0,pi]^2."""
import numpy as np
from scipy import integrate

def ratio(state, eps, kx, ky):
    X, Y = np.sin(kx/2)**2, np.sin(ky/2)**2
    Xp, Yp = np.cos(kx/2)**2, np.cos(ky/2)**2
    if state == "neel":
        amb = 2*X*Y + 2*eps*(X*Yp + Y*Xp)
        apb = 2*Xp*Yp + 2*eps*(Xp*Y + Yp*X)
    else:  # collinear, a = 1+cy+2eps = 2Y'+2eps, b = cx(2Y' + 2eps*cy)
        # 1 - cx cy = 2(X Y' + Y X'),  1 + cx cy = 2(X' Y' + X Y)
        amb = 4*X*Yp + 4*eps*(X*Yp + Y*Xp)
        apb = 4*Xp*Yp + 4*eps*(Xp*Yp + X*Y)
    a = (amb + apb)/2
    return a/np.sqrt(amb*apb)

def pieces(eps):
    """[0,pi] -> 2 pieces with sinh clustering at 0 and at pi (scale sqrt(eps))."""
    s = np.sqrt(eps); T = np.arcsinh((np.pi/2)/s)
    return [(lambda t: s*np.sinh(t), lambda t: s*np.cosh(t), T),
            (lambda t: np.pi - s*np.sinh(t), lambda t: s*np.cosh(t), T)]

def delta_gl(state, eps, n=400):
    """tensor Gauss-Legendre in the sinh variables, n points per piece and axis, split in 8 panels."""
    x, w = np.polynomial.legendre.leggauss(n//8)
    tot = 0.0
    P = pieces(eps)
    T = P[0][2]
    ed = np.linspace(0, T, 9)
    t = np.concatenate([(a+b)/2 + (b-a)/2*x for a, b in zip(ed[:-1], ed[1:])])
    wt = np.concatenate([(b-a)/2*w for a, b in zip(ed[:-1], ed[1:])])
    for fx, jx, _ in P:
        for fy, jy, _ in P:
            KX, KY = np.meshgrid(fx(t), fy(t), indexing="ij")
            W = np.outer(wt*jx(t), wt*jy(t))
            tot += np.sum(W*ratio(state, eps, KX, KY))
    return (tot/np.pi**2 - 1)/2

def delta_quad(state, eps, tol=1e-11):
    tot = 0.0
    for fx, jx, T in pieces(eps):
        for fy, jy, _ in pieces(eps):
            inner = lambda ty: integrate.quad(lambda tx: ratio(state, eps, fx(tx), fy(ty))*jx(tx), 0, T, epsabs=tol, epsrel=tol, limit=400)[0]
            tot += integrate.quad(lambda ty: inner(ty)*jy(ty), 0, T, epsabs=tol, epsrel=tol, limit=400)[0]
    return (tot/np.pi**2 - 1)/2

def _graded(n, levels, ratio=0.25):
    """GL nodes on [0,1] with panels graded geometrically toward 0."""
    x, w = np.polynomial.legendre.leggauss(n)
    ed = np.r_[0, ratio**np.arange(levels, -1, -1)]
    t = np.concatenate([(a+b)/2 + (b-a)/2*x for a, b in zip(ed[:-1], ed[1:])])
    wt = np.concatenate([(b-a)/2*w for a, b in zip(ed[:-1], ed[1:])])
    return t, wt

def delta_duffy(state, eps, n=30, levels=8):
    """Second method: in the sinh variables (t1,t2) in [0,T]^2, Duffy-split into two triangles
    from the (singular) corner t=0, graded Gauss-Legendre in u and in v (toward both ends)."""
    P = pieces(eps); T = P[0][2]
    u, wu = _graded(n, levels)
    v1, wv1 = _graded(n, levels)
    v = np.r_[v1/2, 1 - v1[::-1]/2]; wv = np.r_[wv1/2, wv1[::-1]/2]
    U, V = np.meshgrid(u, v, indexing="ij"); W = np.outer(wu, wv)
    tot = 0.0
    for fx, jx, _ in P:
        for fy, jy, _ in P:
            for swap in (False, True):
                t1, t2 = T*U, T*U*V
                if swap: t1, t2 = t2, t1
                tot += np.sum(W*T*T*U*ratio(state, eps, fx(t1), fy(t2))*jx(t1)*jy(t2))
    return (tot/np.pi**2 - 1)/2
