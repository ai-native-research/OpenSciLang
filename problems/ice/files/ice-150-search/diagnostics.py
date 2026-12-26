"""Independent radial second derivatives, structure and threshold checks.
Calls water only for the official reference and for finite differences.
dainuofei. CC BY 4.0.
"""
from collections import Counter

import numpy as np
import water


def finite(*items):
    """Check each component before comparisons or any reduction can hide a NaN."""
    if any(not np.isfinite(x).all() for x in items):
        raise ValueError('nonfinite diagnostic')


def geometry(mols, model):
    """O, H, H and M. The input has already been projected to rigid geometry."""
    x = np.asarray(mols)
    finite(x)
    q, d, _, _ = water.MODELS[model]
    z = x[:, 1] + x[:, 2] - 2 * x[:, 0]
    m = x[:, 0] + d * z / np.linalg.norm(z, axis=1)[:, None]
    finite(m)
    return np.concatenate((x, m[:, None]), axis=1), np.array([0., q, q, -2*q])


def pair_terms(mols, model, second=True):
    """Unweighted rotation vectors about O and translations of O, at zero."""
    p, charges = geometry(mols, model)
    n = len(mols)
    a12, c6 = water.MODELS[model][2:]
    i, j = np.tril_indices(n, -1)
    arm = p - p[:, :1]
    hi = np.zeros((n, 6, 6))
    hij = np.zeros((len(i), 6, 6))
    grad = np.zeros_like(arm)
    # The three columns map infinitesimal rotation vectors to site shifts.
    jac = np.empty((n, 4, 3, 6))
    jac[..., :3] = np.eye(3)
    jac[..., 3:] = np.cross(np.eye(3), arm[:, :, None, :]).swapaxes(-1, -2)
    finite(jac)
    terms = np.zeros(3)
    for a, b in [(0, 0)] + [(a, b) for a in range(1, 4) for b in range(1, 4)]:
        r = p[i, a] - p[j, b]
        s = 1 / np.sum(r*r, axis=1)
        if a == 0:
            rep, att = a12*s**6, -c6*s**3
            terms[:2] = rep.sum(), att.sum()
            alpha = (-12*rep - 6*att) * s
            beta = (168*rep + 48*att) * s**2
        else:
            e = water.COULOMB*charges[a]*charges[b]*np.sqrt(s)
            terms[2] += e.sum()
            alpha, beta = -e*s, 3*e*s**2
        finite(s, alpha, beta, terms)
        if not second:
            continue
        np.add.at(grad[:, a], i, alpha[:, None]*r)
        np.add.at(grad[:, b], j, -alpha[:, None]*r)
        k = (np.eye(3)*alpha[:, None, None]
             + beta[:, None, None]*(r[:, :, None]*r[:, None, :]))
        u, v = jac[i, a], jac[j, b]
        uk, vk = u.transpose(0, 2, 1) @ k, v.transpose(0, 2, 1) @ k
        np.add.at(hi, i, uk @ u)
        np.add.at(hi, j, vk @ v)
        hij -= uk @ v
    if not second:
        return terms
    # Curvature of the site map exp([w]x) arm, including internal moments.
    ga = grad.transpose(0, 2, 1) @ arm
    hi[:, 3:, 3:] += (ga + ga.transpose(0, 2, 1))/2
    hi[:, 3:, 3:] -= np.trace(ga, axis1=1, axis2=2)[:, None, None]*np.eye(3)
    h = np.empty((n, n, 6, 6))
    h[i, j], h[j, i] = hij, hij.transpose(0, 2, 1)
    h[np.arange(n), np.arange(n)] = hi
    h = h.transpose(0, 2, 1, 3).reshape(6*n, 6*n)
    gradient = np.einsum('iax,iaxp->ip', grad, jac).ravel()
    finite(grad, gradient, h)
    return terms, gradient, h


def curvatures(mols, model, do_test=True):
    terms, g, h = pair_terms(mols, model)
    e, grad = water.gradient(mols, model)
    finite(e, grad)
    if abs(e-sum(terms)) > 1e-6 or np.max(np.abs(g-grad)) > 1e-7:
        raise RuntimeError("energy or gradient mismatch")
    if np.max(np.abs(h-h.T)) > 1e-8:
        raise RuntimeError("asymmetric Hessian")
    values, vectors = np.linalg.eigh(h)
    finite(values, vectors)
    # Check the weakest internal direction and one random direction. Compute
    # directional second differences from the *other* energy implementation.
    errors = []
    if do_test:
        seed = np.random.default_rng(614)
        for v in (vectors[:, 6], seed.normal(size=len(g))):
            v = v / np.linalg.norm(v)
            step = .003
            def energy(t):
                return water.energy(water.moved(mols, (t*v).tolist()), model)
            oracle = (energy(step)+energy(-step)-2*e)/step**2
            hv = np.einsum('ij,j->i',h,v,optimize=False)
            difference = np.einsum('i,i->',v,hv,optimize=False)-oracle
            finite(v, hv, oracle, difference)
            errors.append(abs(difference))
    return float(np.max(np.abs(values[:6]))), float(values[6]), max(errors, default=0.)


def core_at(mols, cutoff=3.5, all_inside=False):
    """Alternative computation of the l=3 correlations and components."""
    p = np.asarray(mols)[:, 0]
    n = len(p)
    u = p[None] - p[:, None]
    d = np.linalg.norm(u, axis=-1)
    finite(cutoff, p, d)
    np.fill_diagonal(d, np.inf)
    # Fixed tie order. all_inside includes *all* neighbours in correlations
    # and labels only an oxygen with exactly four.
    near = [a[d[i, a] < cutoff] for i, a in enumerate(np.argsort(d, kind='stable'))]
    if not all_inside:
        near = [a[:4] for a in near]
    t3 = np.zeros((n, 27))
    t1 = np.zeros((n, 3))
    for i, a in enumerate(near):
        v = u[i, a] / d[i, a, None]
        t3[i] = np.einsum('ia,ib,ic->abc', v, v, v).ravel()
        t1[i] = v.sum(axis=0)
    k = (5*np.einsum('ia,ja->ij',t3,t3)-3*np.einsum('ia,ja->ij',t1,t1))/2
    base = np.maximum(k.diagonal(), 0.)**.5
    c = k / np.maximum(1e-12, base[None]*base[:, None])
    finite(t3, t1, k, c)
    kinds = ['']*n
    adj = [set() for _ in range(n)]
    for i, a in enumerate(near):
        if len(a)==4:
            v = c[i, a]
            st = sum(v <= -.8)
            ec = sum((v >= -.35) & (v <= .25))
            if st==4:
                kinds[i] = 'Ic'
            if st==3 and ec==1:
                kinds[i] = 'Ih'
        for j in a:
            adj[i].add(int(j))
            adj[j].add(i)
    left = {i for i, kind in enumerate(kinds) if kind}
    groups = []
    while left:
        todo = {min(left)}
        group = []
        while todo:
            x = todo.pop()
            group.append(x)
            left.remove(x)
            todo |= left & adj[x]
        groups.append(sorted(group))
    return kinds, max(groups, key=len, default=[])


def rings(mols):
    """Counts of undirected chordless simple cycles; includes nonprimitive cycles."""
    edges = {tuple(sorted(e)) for e in water.bonds(mols)}
    adj = [set() for _ in mols]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
    counts = [0]*7

    def visit(path):
        s, last = path[0], path[-1]
        if len(path) >= 3 and s in adj[last]:
            if path[1] < last:
                counts[len(path)] += 1
            return
        if len(path) < 6:
            for w in adj[last]:
                if w>s and w not in path and adj[w].isdisjoint(path[1:-1]):
                    visit(path+[w])
    for start in range(len(mols)):
        visit([start])
    return counts[4:]


def describe(mols, model):
    kinds, core = water.ice(mols)
    if core_at(mols) != (kinds, core):
        raise RuntimeError("independent core mismatch")
    absolute_zero, weakest, error = curvatures(mols, model)
    if absolute_zero > 1e-4 or weakest < 1e-4 or error > .005:
        raise RuntimeError(f"curvature: {absolute_zero} {weakest} {error}")
    bonds = water.bonds(mols)
    donors = Counter(i for i,j in bonds)
    acceptors = Counter(j for i,j in bonds)
    full = {i for i in range(len(mols)) if donors[i]==acceptors[i]==2}
    return (f'{absolute_zero:.3g}', f'{weakest:.7f}', f'{error:.3g}',
            *rings(mols), len(full), len(full.intersection(core)), len(core_at(mols, 3.4)[1]), len(core),
            len(core_at(mols, 3.6)[1]), len(core_at(mols, all_inside=True)[1]),
            ' '.join(str(i) for i in core))


def test_controls(mols, model):
    """Rigid transformation, atom permutation, stationary vs perturbed."""
    e, g = water.gradient(mols, model)
    v = np.array(mols)[::-1, [0, 2, 1]][..., [1, 2, 0]] + np.array([1., -2., .5])
    e2 = sum(pair_terms(v.tolist(), model, second=False))
    finite(e, g, e2)
    if abs(e-e2) > 1e-6:
        raise RuntimeError("isometry")
    for p in mols:
        if not water.rigid(p)[1] <= 1e-8:
            raise RuntimeError("projection")
    x = np.zeros(6*len(mols))
    x[:6] = [.03, -.011, .03, .01, .04, -.02]
    away = water.moved(mols, x)
    e3, g3 = water.gradient(away, model)
    finite(e3, g3)
    if e3 <= e or np.max(np.abs(g3)) < .01:
        raise RuntimeError("perturbation was not detected")
    print("control", model, "isometry delta", f"{abs(e2-e):.3g}",
          "perturbed max gradient", f"{np.max(np.abs(g3)):.4f}")
