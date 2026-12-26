# Independent ED for J1-J2 open square lattice with weak wrap bonds (verifier's own code)
import sys, time, itertools, numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import eigsh, LinearOperator
from math import comb

def build(Lx, Ly):
    N = Lx*Ly
    site = lambda x, y: (x % Lx) + Lx*(y % Ly)
    bonds = {}  # class -> list of pairs
    seen = set()
    def add(cls, i, j):
        p = (min(i,j), max(i,j)); assert p not in seen and i != j, p; seen.add(p)
        bonds.setdefault(cls, []).append(p)
    for y in range(Ly):
        for x in range(Lx):
            # NN +x
            cx = (x+1 >= Lx)
            add('xNN' if cx else 'inNN', site(x,y), site(x+1,y))
            cy = (y+1 >= Ly)
            add('yNN' if cy else 'inNN', site(x,y), site(x,y+1))
            # diagonals (x,y)-(x+1,y+1) and (x+1,y)-(x,y+1)
            tag = {(False,False):'inD',(True,False):'xD',(False,True):'yD',(True,True):'xyD'}[(cx,cy)]
            add(tag, site(x,y), site(x+1,y+1))
            add(tag, site(x+1,y), site(x,y+1))
    # Sz=0 basis
    t=time.time()
    from itertools import combinations
    # generate via numpy: use gosper-free approach: all ints with popcount N/2
    states = np.array([sum(1<<k for k in c) for c in combinations(range(N), N//2)], dtype=np.int64)
    states.sort()
    print('basis', len(states), time.time()-t, flush=True)
    mats = {}
    for cls, bl in bonds.items():
        rows=[]; cols=[]; diag=np.zeros(len(states))
        for (i,j) in bl:
            d = ((states>>i) ^ (states>>j)) & 1
            diag += 0.25*(1-2*d)
            idx = np.nonzero(d)[0]
            tgt = states[idx] ^ ((1<<i)|(1<<j))
            col = np.searchsorted(states, tgt)
            rows.append(idx.astype(np.int32)); cols.append(col.astype(np.int32))
        r=np.concatenate(rows); c=np.concatenate(cols)
        M = sp.csr_matrix((np.full(len(r),0.5), (r,c)), shape=(len(states),)*2)
        M = M + sp.diags(diag)
        mats[cls] = M.tocsr()
        print(cls, len(bl), M.nnz, time.time()-t, flush=True)
    # symmetry permutations
    def sitemap_state(f):
        new = np.zeros_like(states)
        for k in range(N):
            new |= ((states>>k)&1) << f(k)
        return np.searchsorted(states, new)
    Rx = sitemap_state(lambda k: (Lx-1-k%Lx) + Lx*(k//Lx))
    Ry = sitemap_state(lambda k: (k%Lx) + Lx*(Ly-1-k//Lx))
    Fl = np.searchsorted(states, states ^ ((1<<N)-1))
    return states, bonds, mats, (Rx, Ry, Fl)

def make_proj(perms, chars):
    def P(v):
        out = v.copy()
        for g, ch in zip(perms, chars):
            out = 0.5*(out + ch*out[g])
        return out
    return P

def solve(mats, perms, chars, coeffs, k, v0=None):
    n = mats['inNN'].shape[0]
    P = make_proj(perms, chars)
    def mv(v):
        v = P(np.asarray(v).ravel())
        out = np.zeros(n)
        for cls, c in coeffs.items():
            if c != 0: out += c*(mats[cls] @ v)
        return P(out)
    op = LinearOperator((n,n), matvec=mv, dtype=float)
    if v0 is None:
        rng = np.random.default_rng(1); v0 = P(rng.standard_normal(n))
    w, V = eigsh(op, k=k, which='SA', tol=1e-13, v0=v0)
    o = np.argsort(w); w=w[o]; V=V[:,o]
    res = []
    for q in range(k):
        Hv = mv(V[:,q]); res.append(np.linalg.norm(Hv - w[q]*V[:,q]))
    return w, V, res

def coeffs_of(g, a, b):
    return {'inNN':1.0, 'inD':g, 'xNN':a, 'yNN':a, 'xD':g*b, 'yD':g*b, 'xyD':g*b}
