# Independent lattice sums for periodic arrangements X = L + {x_1..x_m}; per-atom S6, S12.
import numpy as np, math, itertools
def sums(B, X, Rc):
    """B: 3x3 rows = lattice basis; X: m x 3 cartesian atoms. Returns per-atom S6,S12 (r<=Rc), dmin, count."""
    B = np.asarray(B, float); X = np.asarray(X, float); m = len(X)
    G = np.linalg.inv(B)  # columns dual
    # bound on integer ranges: |n_i| <= (Rc+diam)*|row i of inv(B)^T|
    diam = 2 * max(np.linalg.norm(x) for x in X) + 1e-9
    nmax = [int(math.ceil((Rc + diam) * np.linalg.norm(G[:, i]))) + 1 for i in range(3)]
    rng = [np.arange(-n, n + 1) for n in nmax]
    N = np.stack(np.meshgrid(*rng, indexing='ij'), -1).reshape(-1, 3)
    T = N @ B
    S6 = S12 = 0.0; dmin = np.inf; cnt = 0
    for i in range(m):
        for j in range(m):
            D = T + (X[j] - X[i])
            r2 = np.einsum('ij,ij->i', D, D)
            r2 = r2[(r2 > 1e-12) & (r2 <= Rc * Rc)]
            S6 += math.fsum(r2 ** -3); S12 += math.fsum(r2 ** -6)
            dmin = min(dmin, math.sqrt(r2.min())); cnt += len(r2)
    return S6 / m, S12 / m, dmin, cnt / m
def tail6(Rc, rho, n=6):
    """packing bound for sum_{|v|>Rc} |v|^-n around one atom, all atoms pairwise >= 2 rho apart."""
    u = Rc - 2 * rho
    if n == 6:
        I = u**-3/3 + 2*rho*u**-4/4 + rho*rho*u**-5/5
    return 4 * math.pi * I / (4/3 * math.pi * rho**3)
def ninerR(H, d=0.0):
    """9R in hexagonal setting, 9 atoms per conventional cell, in-plane nn 1, sequence ABABCBCAC."""
    s3 = math.sqrt(3)
    B = [[1, 0, 0], [0.5, s3/2, 0], [0, 0, 9*H]]
    pos = {'A': (0, 0), 'B': (0.5, s3/6), 'C': (1.0, s3/3)}
    seq = 'ABABCBCAC'
    X = []
    for i, c in enumerate(seq):
        # layers whose two neighbours differ are 'c' type; equal -> 'h' type
        z = i * H
        X.append([pos[c][0], pos[c][1], z])
    return B, X
def hagg(seq):
    o = 'ABC'; return ''.join('+' if (o.index(seq[(i+1) % len(seq)]) - o.index(seq[i])) % 3 == 1 else '-' for i in range(len(seq)))
