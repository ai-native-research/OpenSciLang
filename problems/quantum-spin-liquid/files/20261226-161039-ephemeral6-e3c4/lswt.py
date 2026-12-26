"""Linear spin-wave theory for the square-lattice J1-J2 Heisenberg model, Neel (pi,pi) state.
H = J1 sum_<ij> S_i.S_j + J2 sum_<<ij>> S_i.S_j, J1=1, g=J2/J1.
Holstein-Primakoff to quadratic order (O(S)), sublattice B rotated by pi about x.
 A_k = 4 S J1 [1 - g (1 - gamma2_k)],  B_k = 4 S J1 gamma1_k
 gamma1 = (cos kx + cos ky)/2,  gamma2 = cos kx cos ky
 delta(g) = (1/2)[ < A/sqrt(A^2-B^2) >_BZ - 1 ],  m = S - delta
 E/N = -2 S^2 (1-g) + (1/2) < omega_k - A_k >,   omega = sqrt(A^2-B^2)
"""
import numpy as np, sys
from numpy.polynomial.legendre import leggauss

def f_ratio(kx, ky, g):
    c1, c2 = np.cos(kx), np.cos(ky)
    a = 1 - g*(1 - c1*c2); b = 0.5*(c1 + c2)
    return a/np.sqrt((a-b)*(a+b))

def f_omega(kx, ky, g):  # (omega - A)/(4S)
    c1, c2 = np.cos(kx), np.cos(ky)
    a = 1 - g*(1 - c1*c2); b = 0.5*(c1 + c2)
    return np.sqrt((a-b)*(a+b)) - a

# Method 1: symmetry + Duffy transform. BZ average = avg over [0,pi]^2 (even in kx,ky);
# integrand invariant under k -> (pi,pi)-k (gamma1 -> -gamma1, gamma2 unchanged), so
# avg = 2/pi^2 * integral over triangle kx+ky<=pi; Duffy map (kx,ky)=pi*u*(1-v, v), J = pi^2 u
# removes the 1/|k| singularity at the origin. Composite Gauss-Legendre in u (graded near u=1
# where (pi,0) becomes soft as g->1/2).
def avg_duffy(fun, g, n, nsub=1):
    x, w = leggauss(n); x = 0.5*(x+1); w = 0.5*w
    # composite in u with geometric grading toward u=1
    if nsub > 1:
        edges = 1 - np.concatenate([[1.0], 0.25**np.arange(1, nsub), [0.0]])
        edges = np.unique(np.clip(edges, 0, 1))
    else:
        edges = np.array([0.0, 1.0])
    U, WU = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        U.append(lo + (hi-lo)*x); WU.append((hi-lo)*w)
    U = np.concatenate(U); WU = np.concatenate(WU)
    # in v also grade toward v=0 and v=1 (edge points (pi,0),(0,pi))
    V, WV = [], []
    vedges = np.unique(np.concatenate([0.5*0.25**np.arange(nsub)[::-1]*0 + 0.5*(1-(1-0.25**np.arange(nsub))), [0,0.5,1]])) if nsub>1 else np.array([0.0,1.0])
    if nsub > 1:
        left = 0.5*0.25**np.arange(nsub)  # 0.5,0.125,...
        vedges = np.unique(np.concatenate([[0.0], left, 1-left, [1.0]]))
    for lo, hi in zip(vedges[:-1], vedges[1:]):
        V.append(lo + (hi-lo)*x); WV.append((hi-lo)*w)
    V = np.concatenate(V); WV = np.concatenate(WV)
    uu, vv = np.meshgrid(U, V, indexing='ij')
    kx = np.pi*uu*(1-vv); ky = np.pi*uu*vv
    val = fun(kx, ky, g)*uu
    return 2*np.einsum('i,j,ij->', WU, WV, val)  # (2/pi^2)*pi^2

# Method 2: plain midpoint grid on full BZ, N x N (independent of all symmetry/transform)
def avg_mid(fun, g, N):
    k = -np.pi + (np.arange(N)+0.5)*2*np.pi/N
    tot = 0.0
    for i in range(0, N, 512):
        kx = k[i:i+512, None]
        tot += fun(kx, k[None, :], g).sum()
    return tot/N**2

if __name__ == '__main__':
    for n in (20, 40, 80, 160):
        print(n, repr(avg_duffy(f_ratio, 0.0, n)), repr(avg_duffy(f_omega, 0.0, n)))
