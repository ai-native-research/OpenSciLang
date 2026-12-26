"""Independent second-variation check on explicit supercells.
Uses from wpmesh only: mesh topology/geometry arrays (P, B, tg, ts, tt, tci, tcj, box) and relax() for the equilibrium.
Area, volumes, their gradients, the Lagrangian Hessian (central FD of my own analytic gradient), the null space
of the volume constraints, and the mass are all computed here."""
import sys, time, numpy as np, scipy.linalg as sla
from wpmesh import Mesh, relax
m = int(sys.argv[1]); rep = tuple(int(a) for a in sys.argv[2:5])
t0 = time.time()
me = Mesh(m, rep); q, p, res = relax(me, verbose=False)
B = me.B.tocsr(); n = me.ncell
def corners(q):
    X = me.P + (B @ q).reshape(-1, 3)
    return X[me.tg] + me.ts * me.box
def energy(q):
    C = corners(q); Cj = C - (me.tt*me.box)[:, None, :]
    A = 0.5*np.linalg.norm(np.cross(C[:,1]-C[:,0], C[:,2]-C[:,0]), axis=1).sum()
    vi = np.einsum('ij,ij->i', C[:,0], np.cross(C[:,1], C[:,2]))/6
    vj = np.einsum('ij,ij->i', Cj[:,0], np.cross(Cj[:,1], Cj[:,2]))/6
    V = np.bincount(me.tci, vi, n) - np.bincount(me.tcj, vj, n)
    return A, V
def grads(q):
    C = corners(q); Cj = C - (me.tt*me.box)[:, None, :]; T = len(C)
    a, b, c = C[:,0], C[:,1], C[:,2]
    N = np.cross(b-a, c-a); nh = N/np.linalg.norm(N, axis=1)[:, None]
    # dA/da = 0.5 * (c-b) x nh  etc. (rotated opposite edge)
    gA = 0.5*np.stack([np.cross(c-b, nh), np.cross(a-c, nh), np.cross(b-a, nh)], 1)
    gA = -gA  # sign: d|N|/dx = nh . dN/dx ; check below by FD
    def gv(C):
        return np.stack([np.cross(C[:,1], C[:,2]), np.cross(C[:,2], C[:,0]), np.cross(C[:,0], C[:,1])], 1)/6
    gi, gj = gv(C), gv(Cj)
    nv = me.nv; idx = me.tg
    GA = np.zeros((nv, 3)); np.add.at(GA, idx, gA)
    GV = np.zeros((n, nv, 3)); np.add.at(GV, (me.tci[:, None], idx), gi); np.add.at(GV, (me.tcj[:, None], idx), -gj)
    gAq = B.T @ GA.ravel(); J = np.array([B.T @ GV[k].ravel() for k in range(n)])
    return gAq, J
# FD check of my gradient
rng = np.random.default_rng(0); d = rng.normal(size=me.ndof); h = 1e-6
gA, J = grads(q)
A1, V1 = energy(q+h*d); A0, V0 = energy(q-h*d)
print('FD check dA', (A1-A0)/(2*h), gA@d, ' dV maxerr', np.abs((V1-V0)/(2*h) - J@d).max())
# KKT residual with their p, but my own p from least squares as well
pl = np.linalg.lstsq(J.T, gA, rcond=None)[0]
print(f'm={m} rep={rep} cells={n} dofs={me.ndof}  |gA - J^T p_ls|={np.abs(gA-J.T@pl).max():.1e}  vol dev {np.abs(energy(q)[1]-np.prod(me.box)/n).max():.1e}')
def gL(qq):
    C = corners(qq); Cj = C - (me.tt*me.box)[:, None, :]
    a, b, c = C[:,0], C[:,1], C[:,2]
    N = np.cross(b-a, c-a); nh = N/np.linalg.norm(N, axis=1)[:, None]
    gA = -0.5*np.stack([np.cross(c-b, nh), np.cross(a-c, nh), np.cross(b-a, nh)], 1)
    gv = lambda C: np.stack([np.cross(C[:,1], C[:,2]), np.cross(C[:,2], C[:,0]), np.cross(C[:,0], C[:,1])], 1)/6
    g = gA - pl[me.tci][:, None, None]*gv(C) + pl[me.tcj][:, None, None]*gv(Cj)
    G = np.zeros((me.nv, 3)); np.add.at(G, me.tg, g)
    return B.T @ G.ravel()
print('gL consistency', np.abs(gL(q) - (gA - J.T@pl)).max())
hh = 1e-5; H = np.zeros((me.ndof, me.ndof))
for k in range(me.ndof):
    e = np.zeros(me.ndof); e[k] = hh
    H[:, k] = (gL(q+e) - gL(q-e))/(2*hh)
asym = np.abs(H-H.T).max(); H = (H+H.T)/2
Z = sla.null_space(J, rcond=1e-10)
C = corners(q); ar = 0.5*np.linalg.norm(np.cross(C[:,1]-C[:,0], C[:,2]-C[:,0]), axis=1)
va = np.bincount(me.tg.ravel(), np.repeat(ar/3, 3), me.nv); Md = va[me.dof_v]
Hz = Z.T @ H @ Z
ev0 = np.linalg.eigvalsh(Hz)
w = sla.eigh(Hz, Z.T @ (Md[:, None]*Z), eigvals_only=True)
print(f'rank J={me.ndof-Z.shape[1]}  H asym {asym:.1e}  #neg eig of Z^T H Z (mass-free)={int((ev0<0).sum())}  min {ev0.min():.3e}')
print('lowest constrained eigenvalues (lumped mass):', np.round(w[:14], 5))
print('time', round(time.time()-t0, 1))
