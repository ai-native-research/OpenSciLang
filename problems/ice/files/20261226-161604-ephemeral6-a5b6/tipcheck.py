"""Independent rigid TIP4P-class energy, rigid-body relaxation and CHILL+ ice labels.

Written from the model papers (Jorgensen et al. 1983; Abascal & Vega 2005;
Abascal et al. 2005) and Nguyen & Molinero 2015 (CHILL+), without reading the
topic's water.py or the record's recheck.py.

Usage:
  python tipcheck.py energy MODEL FILE...          energy, max force, max torque
  python tipcheck.py relax MODEL IN.xyz OUT.xyz     rigid-body L-BFGS
  python tipcheck.py ice FILE...                    largest ice cluster, two conventions
  python tipcheck.py ccd DIR ENERGIES               CCD positive control
"""
import sys, time
import numpy as np
from scipy.optimize import minimize
from scipy.special import sph_harm_y

KE = 1389.35457      # kJ mol^-1 A e^-2 (CODATA 2018: e^2 N_A / (4 pi eps0))
KCAL = 4.184
RGAS = 0.00831446262  # kJ mol^-1 K^-1

def lj(sigma, eps_k):
    eps = eps_k * RGAS
    return 4 * eps * sigma**12, 4 * eps * sigma**6

MODELS = {
    # name: (qH, dOM, A, C)
    "tip4p": (0.52, 0.15, 600e3 * KCAL, 610 * KCAL),
    "tip4p-2005": (0.5564, 0.1546) + lj(3.1589, 93.2),
    "tip4p-ice": (0.5897, 0.1577) + lj(3.1668, 106.1),
}

def read(path):
    with open(path) as f:
        lines = f.read().splitlines()
    n = int(lines[0].split()[0])
    comment = lines[1]
    el, xyz = [], []
    for l in lines[2:2 + n]:
        p = l.split()
        el.append(p[0]); xyz.append([float(v) for v in p[1:4]])
    xyz = np.array(xyz)
    el = np.array(el)
    assert n % 3 == 0 and all(el[0::3] == "O") and all(el[1::3] == "H") and all(el[2::3] == "H"), path
    return xyz.reshape(-1, 3, 3), comment

def write(path, mols, comment):
    with open(path, "w") as f:
        f.write(f"{3*len(mols)}\n{comment}\n")
        for m in mols:
            for e, r in zip("OHH", m):
                f.write(f"{e} {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}\n")

def msite(mols, d):
    o = mols[:, 0]
    b = (mols[:, 1] - o) + (mols[:, 2] - o)
    b /= np.linalg.norm(b, axis=1)[:, None]
    return o + d * b

def sites_of(mols, model):
    qH, d, A, C = MODELS[model]
    m = msite(mols, d)
    # charged sites: H1, H2, M ; LJ site: O
    s = np.stack([mols[:, 1], mols[:, 2], m], axis=1)  # (N,3,3)
    q = np.array([qH, qH, -2 * qH])
    return s, q

def energy_forces(mols, model):
    """Return E and forces on O,H,H,M sites (M force redistributed later)."""
    qH, d, A, C = MODELS[model]
    N = len(mols)
    s, q = sites_of(mols, model)
    iu, ju = np.triu_indices(N, 1)
    # LJ O-O
    rOO = mols[iu, 0] - mols[ju, 0]
    r2 = np.einsum("ij,ij->i", rOO, rOO)
    ir6 = 1 / r2**3
    E = np.sum(A * ir6**2 - C * ir6)
    fmag = (12 * A * ir6**2 - 6 * C * ir6) / r2   # F_i = fmag * rij
    fO = np.zeros((N, 3))
    np.add.at(fO, iu, fmag[:, None] * rOO)
    np.add.at(fO, ju, -fmag[:, None] * rOO)
    fs = np.zeros((N, 3, 3))
    for a in range(3):
        for b in range(3):
            r = s[iu, a] - s[ju, b]
            rr = np.sqrt(np.einsum("ij,ij->i", r, r))
            qq = KE * q[a] * q[b]
            E += np.sum(qq / rr)
            f = (qq / rr**3)[:, None] * r
            np.add.at(fs[:, a], iu, f)
            np.add.at(fs[:, b], ju, -f)
    return E, fO, fs, s

def com_torque(mols, model):
    """Energy, net force and torque (about O) per rigid molecule."""
    E, fO, fs, s = energy_forces(mols, model)
    o = mols[:, 0]
    F = fO + fs.sum(axis=1)
    T = np.cross(s - o[:, None, :], fs).sum(axis=1)
    return E, F, T

def skew(w):
    z = np.zeros(w.shape[:-1])
    return np.stack([np.stack([z, -w[..., 2], w[..., 1]], -1),
                     np.stack([w[..., 2], z, -w[..., 0]], -1),
                     np.stack([-w[..., 1], w[..., 0], z], -1)], -2)

def expm_so3(w):
    th = np.linalg.norm(w, axis=-1)[..., None, None]
    K = skew(w)
    th_s = np.where(th < 1e-12, 1.0, th)
    a = np.where(th < 1e-12, 1.0, np.sin(th_s) / th_s)
    b = np.where(th < 1e-12, 0.5, (1 - np.cos(th_s)) / th_s**2)
    return np.eye(3) + a * K + b * K @ K

def jl(w):
    th = np.linalg.norm(w, axis=-1)[..., None, None]
    K = skew(w)
    th_s = np.where(th < 1e-8, 1.0, th)
    b = np.where(th < 1e-8, 0.5, (1 - np.cos(th_s)) / th_s**2)
    c = np.where(th < 1e-8, 1 / 6, (th_s - np.sin(th_s)) / th_s**3)
    return np.eye(3) + b * K + c * K @ K

def place(ref, x):
    N = len(ref)
    x = x.reshape(N, 2, 3)
    t, w = x[:, 0], x[:, 1]
    R = expm_so3(w)
    o = ref[:, 0]
    rel = ref - o[:, None, :]
    return (o + t)[:, None, :] + np.einsum("nij,nkj->nki", R, rel)

def relax(mols, model, gtol=1e-5, rounds=30, verbose=False):
    cur = mols.copy()
    for it in range(rounds):
        ref = cur.copy()
        def fun(x):
            m = place(ref, x)
            E, F, T = com_torque(m, model)
            w = x.reshape(-1, 2, 3)[:, 1]
            gw = -np.einsum("nji,nj->ni", jl(w), T)
            g = np.stack([-F, gw], axis=1).ravel()
            return E, g
        res = minimize(fun, np.zeros(cur.size * 2 // 3), jac=True, method="L-BFGS-B",
                       options=dict(maxiter=400, gtol=gtol, ftol=1e-15, maxcor=30))
        cur = place(ref, res.x)
        E, F, T = com_torque(cur, model)
        mf, mt = np.abs(F).max(), np.abs(T).max()
        if verbose:
            print(f"  round {it} E={E:.6f} maxF={mf:.2e} maxT={mt:.2e} nit={res.nit}", flush=True)
        if mf < 2e-4 and mt < 2e-4:
            break
    return cur, E, mf, mt

# ---------------- CHILL+ -----------------
def q3(o, nb_lists):
    N = len(o)
    Q = np.zeros((N, 7), complex)
    for i, nb in enumerate(nb_lists):
        if len(nb) == 0:
            continue
        r = o[nb] - o[i]
        rr = np.linalg.norm(r, axis=1)
        theta = np.arccos(np.clip(r[:, 2] / rr, -1, 1))
        phi = np.arctan2(r[:, 1], r[:, 0])
        for k, m in enumerate(range(-3, 4)):
            Q[i, k] = sph_harm_y(3, m, theta, phi).sum()
    return Q

def chill(mols, cut=3.5, mode="nearest4"):
    """mode 'nearest4': up to 4 nearest O within cut; classify those with 4.
       mode 'exact4' : all O within cut; classify only those with exactly 4."""
    o = mols[:, 0]
    D = np.linalg.norm(o[:, None] - o[None], axis=2)
    np.fill_diagonal(D, np.inf)
    nbs = []
    for i in range(len(o)):
        idx = np.where(D[i] < cut)[0]
        idx = idx[np.argsort(D[i, idx])]
        if mode == "nearest4":
            idx = idx[:4]
        nbs.append(idx)
    Q = q3(o, nbs)
    norm = np.sqrt(np.einsum("ij,ij->i", Q, Q.conj()).real)
    lab = np.array(["other"] * len(o), dtype=object)
    for i, nb in enumerate(nbs):
        if len(nb) != 4 or norm[i] == 0:
            continue
        c = np.array([(Q[i] @ Q[j].conj()).real / (norm[i] * norm[j]) for j in nb])
        st = np.sum(c <= -0.8)
        ec = np.sum((c >= -0.35) & (c <= 0.25))
        if st == 4:
            lab[i] = "Ic"
        elif st == 3 and ec == 1:
            lab[i] = "Ih"
        elif ec == 4:
            lab[i] = "clath"
    return lab, nbs, D

def largest_ice(mols, mode, cut=3.5):
    lab, nbs, D = chill(mols, cut, mode)
    ice = set(np.where((lab == "Ic") | (lab == "Ih"))[0])
    # connectivity: ice molecules that are O-O neighbours (< cut)
    best, seen = 0, set()
    for s0 in ice:
        if s0 in seen:
            continue
        stack, size = [s0], 0
        seen.add(s0)
        while stack:
            i = stack.pop(); size += 1
            for j in np.where(D[i] < cut)[0]:
                if j in ice and j not in seen:
                    seen.add(j); stack.append(j)
        best = max(best, size)
    return best, int(np.sum(lab == "Ic")), int(np.sum(lab == "Ih"))

def main():
    cmd = sys.argv[1]
    if cmd == "energy":
        model = sys.argv[2]
        for p in sys.argv[3:]:
            m, c = read(p)
            E, F, T = com_torque(m, model)
            print(f"{p.split('/')[-1]:45s} {model:10s} E={E:.4f}  file:{c.split('E=')[1].split()[0] if 'E=' in c else '?'}  maxF={np.abs(F).max():.1e} maxT={np.abs(T).max():.1e}")
    elif cmd == "relax":
        model, inp, out = sys.argv[2:5]
        m, c = read(inp)
        t0 = time.time()
        m2, E, mf, mt = relax(m, model)
        E0 = com_torque(m, model)[0]
        write(out, m2, f"model={model} n={len(m2)} E={E:.6f} kJ/mol relaxed from {inp.split('/')[-1]}")
        print(f"{inp.split('/')[-1]} -> {model}: E0={E0:.4f} E={E:.4f} maxF={mf:.1e} maxT={mt:.1e} t={time.time()-t0:.0f}s")
    elif cmd == "ice":
        for p in sys.argv[2:]:
            m, c = read(p)
            a = largest_ice(m, "nearest4")
            b = largest_ice(m, "exact4")
            print(f"{p.split('/')[-1]:45s} nearest4: core={a[0]:3d} (Ic {a[1]}, Ih {a[2]})   exact4: core={b[0]:3d} (Ic {b[1]}, Ih {b[2]})")
    elif cmd == "ccd":
        d, ef = sys.argv[2:4]
        ref = [float(x) for x in open(ef).read().split()]
        for n, er in zip(range(2, 22), ref):
            m, c = read(f"{d}/TIP4P-{n}.xyz")
            E, F, T = com_torque(m, "tip4p")
            print(f"n={n:2d} E={E:.5f} CCD={er:.5f} diff={E-er:+.5f} maxF={np.abs(F).max():.1e}")

if __name__ == "__main__":
    main()
