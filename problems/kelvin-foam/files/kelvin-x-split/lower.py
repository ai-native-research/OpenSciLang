"""Lower bound by a shared scalar and full segment traces.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See proof.md.
"""

from collections import defaultdict
from fractions import Fraction as F

from estimates import ETA, GAMMA, LAMBDA, PENALTY, H
from model import DELTA, EM, EPS, JREL, SCALE, SIGNS, display, sqrt_up, v


def stencils(src, grid):
    """Unscaled CR gradient B and bulk diagonal, before the centering update."""
    gradient = [defaultdict(F) for f in range(3)]
    volume = [defaultdict(F) for f in range(3)]
    edge = {}
    for t in grid:
        for i, r in enumerate(t.cr):
            ends = tuple(sorted(t.p1[:i] + t.p1[i + 1 :]))
            assert edge.setdefault(r, ends) == ends
            volume[t.f][r] += t.cap / 3
            x, y = t.z[i]
            for j, s in enumerate(t.cr):
                if r >= s:
                    X, Y = t.z[j]
                    gradient[t.f][r, s] += (x * X + y * Y) * t.ell / t.area
    assert sorted(edge) == list(range(1240))
    for f in range(3):
        for r, val in volume[f].items():
            assert src.local[0][f].get((1241, r), 0) == val
    return gradient, volume, [edge[i] for i in range(1240)]


def prepare(src, parts, lam, penalty):
    matrices, masses, moments, _, _ = src.local
    gradient, volume, _ = parts
    out = []
    for f in range(3):
        A = defaultdict(F, matrices[f])
        # Positive diagonal part of (1+eps)*B in the proof.
        c = (1 + EPS) / DELTA
        omega = F(0)
        if f < 2:
            omega = -1 / A[1241, 1241]
            assert omega > 0 and c >= omega * sum(volume[f].values())
            A[1241, 1241] /= 1 + H
        if penalty:
            A[1240, 1240] -= moments[f][0] / penalty
        price = defaultdict(F, {key: GAMMA * k for key, k in gradient[f].items()})
        for i in range(1240):
            m = masses[f][i]
            A[i, i] -= lam * m
            price[i, i] += ETA * m + H * c * volume[f][i]
        for ij, a in price.items():
            A[ij] -= a
        out.append((A, price, omega, volume[f]))
    return out


def act(lower, u):
    out = [F(0)] * 1240
    for (i, j), x in lower.items():
        out[i] += x * u[j]
        if i != j:
            out[j] += x * u[i]
    return out


def project(A, local, rows, mult):
    # Expand both halves before keeping the global lower triangle. A pullback
    # can map different local coordinates to the same global coordinate.
    def add(i, j, c):
        for r, x in rows[i]:
            for s, y in rows[j]:
                if r >= s:
                    A[r, s] += c * (mult * x * y)

    for (i, j), c in local.items():
        assert i >= j
        add(i, j, c)
        if i != j:
            add(j, i, c)


def incidence(src, space, key, index):
    patches, links = src.topo[:2]
    n, tests, _, coord = space
    f, pair = patches[key]
    a, b = pair

    def lift(k, i):
        return [(base + i, sign) for base, sign in coord[k, pair]]

    rows = [lift(key, i) for i in range(1160)]
    for q in range(4):
        edge, rev = links[key, q]
        rows.extend(lift(edge, 19 - i if rev else i) for i in range(20))
    weights = [t.get(a, 0) - t.get(b, 0) for t in tests]
    rows.append([(n + i, w) for i, w in enumerate(weights) if w])
    if f < 2:
        rows.append([(index, 1)])
    return rows


def assemble(src, field, parts, estimates):
    n, tests, reps, _ = field.space
    idx = SIGNS.index(field.sig)
    lam, penalty = LAMBDA[idx], PENALTY[idx]
    assert len(tests) == int(penalty > 0)
    offset = n + len(tests)
    scalar = offset + 12
    blocks = prepare(src, parts, lam, penalty)
    A = defaultdict(F)
    bulk_T = price_T = F(0)
    for key, mult in reps:
        f = src.topo[0][key][0]
        local, price, omega, d = blocks[f]
        rows = incidence(src, field.space, key, offset)
        offset += int(f < 2)
        project(A, local, rows, mult)
        u = field.u[key]
        t = [F(u[a] + u[b], 2 * SCALE) for a, b in parts[2]]
        # price includes the diagonal of H*bulk. Its negative rank-one part
        # is restored explicitly in this column and in the scalar diagonal.
        column = act(price, t)
        center = sum(x * d[i] for i, x in enumerate(t))
        bulk_T += mult * (
            (1 + EPS) / DELTA * sum(x * x * d[i] for i, x in enumerate(t)) - omega * center**2
        )
        for i, value in enumerate(column):
            x = mult * (value - H * omega * center * d[i])
            price_T += x * t[i]
            for j, sign in rows[i]:
                A[scalar, j] += sign * x
    assert offset == scalar
    credit = H / (1 + H) * (bulk_T - (1 + EPS) * estimates.bulk)
    gain = estimates.gain_g + estimates.gain_m + credit
    assert credit > 0 and 0 < gain < price_T
    A[scalar, scalar] = gain - price_T
    print(
        "Bulk at T, bulk gain, total gain, scalar diagonal",
        display(bulk_T, credit, gain, gain - price_T),
    )
    # Pressure, recentering and y are pairwise uncoupled and negative.
    assert all(A[i, i] < 0 for i in range(n, scalar + 1))
    assert not any(x for (i, j), x in A.items() if i > j >= n)
    return {k: x for k, x in A.items() if x}, scalar + 1, scalar + 1 - n


def transfer(src, sig):
    i = SIGNS.index(sig)
    lam, penalty = LAMBDA[i], PENALTY[i]
    a = F(".66318")
    assert a > GAMMA
    k = src.local[-1] * a / (a - GAMMA)
    moments = src.local[2]
    G = max(g / m for m, g, d in moments)
    D = max(d / m for m, g, d in moments)
    B = (1 + JREL) * sqrt_up(D) + JREL * sqrt_up(G)
    tau = 12
    pay = penalty * (1 + tau) * k * G
    loss = penalty * (1 + F(1, tau)) * B**2
    assert k < F(".000550") and G < F("1.062") and B**2 < F(".001063")
    assert 0 <= pay < 1
    value = (lam / (1 + lam * k / (1 - pay)) - loss - EM) / (1 + JREL)
    print(
        "k G D B^2 f d, finite threshold, continuum lower",
        display(k, G, D, B**2, pay, loss, lam, value),
    )
    return value


def no_gains(src, parts, field):
    """All CR segments, but no auxiliary y. An exact finite counterexample."""
    K, M, moments, _, _ = src.local
    i = SIGNS.index(field.sig)
    val = mass = dot = graph = F(0)
    for key, mult in field.space[2]:
        f = src.topo[0][key][0]
        w = field.w[key]
        u = field.u[key]
        # 2*SCALE times the affine trial, at each CR edge midpoint.
        t = [u[a] + u[b] for a, b in parts[2]]
        q = sum(a * t[r] * t[s] * (1 if r == s else 2) for (r, s), a in K[f].items() if r < 1240)
        if f < 2:
            b = sum(a * t[s] for (r, s), a in K[f].items() if r == 1241 and s < 1240)
            q -= b**2 / K[f][1241, 1241]
        val += mult * q
        mass += mult * sum(m * t[r] ** 2 for r, m in M[f].items())
        dot += mult * w * sum(a * t[s] for (r, s), a in K[f].items() if r == 1240 and s < 1240)
        graph += mult * w * w * moments[f][0]
    if graph:
        val += PENALTY[i] * dot**2 / graph
    assert mass > 0 and val < LAMBDA[i] * mass
    print("All segments, no gains, finite quotient", display(val / mass))


def certify(src, parts, field, estimates):
    no_gains(src, parts, field)
    A, n, r = assemble(src, field, parts, estimates)
    neg, products, margin = v.inertia_bound(A, n, r)
    print(
        "LDL size, lower nnz, negative pivots, products, margin",
        n,
        len(A),
        neg,
        products,
        display(margin),
    )
    return transfer(src, field.sig)
