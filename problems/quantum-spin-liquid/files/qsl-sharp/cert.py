"""Rational posterior checks for interpolating the ground-state map. CC BY 4.0, dainuofei."""

from itertools import product

from line import (
    EPS,
    ETA,
    GRID,
    PAIRS,
    I,
    Q,
    S,
    apply,
    cg,
    dot,
    gauge,
    high,
    np,
    pair,
    require,
    sqrtup,
    up,
)


def orbits():
    result = {}
    for i, pair0 in enumerate(PAIRS):
        variants = set()
        for d, h, v in product((0, 1), repeat=3):

            def f(i, d=d, h=h, v=v):
                x, y = i % 4, i // 4
                if d:
                    x, y = y, x
                return (3 - x if h else x) + 4 * (3 - y if v else y)

            variants.add(tuple(sorted(map(f, pair0))))
        result[PAIRS.index(min(variants))] = sorted(PAIRS.index(z) for z in variants)
    require(sorted(q for key in result.values() for q in key) == I, "orbits")
    return result


def step(a, i, j):
    """Pair a row of the inverse response with a trial vector z. y[j]=0 fixes a gauge."""
    n, v = a.n, a.v
    maps = a.data.maps
    require(a.A[j] != 0, "gauge")
    y = [round(float(t) * GRID) for t in gauge(a.y, a.a, j)[i]]
    require(y[j] == 0, "zero dual")
    z = [round(float(t) * float(n) ** 0.5) for t in ((np.array(y, float) / GRID) @ a.x)]
    for _ in range(4):
        norm = Q(sum(map(abs, y)), GRID)
        nz = sqrtup(Q(dot(z, z), n))
        dz = abs(Q(dot(v, z), n)) + 2 * ETA * nz
        c = (a.data.total - 4 * S * a.rho) * n / 2
        require(c.denominator == 1, "centering")
        c = int(c)
        # 2 GRID S n^{3/2} times (H-rho) z0 - W0 y0.
        b = apply(z, maps, a.A)
        w = apply(v, maps, y)
        m = n * sum(y) - dot(y, a.p)
        rem = [
            GRID * (c * q - n * t) - S * (m * k - n * r)
            for q, t, k, r in zip(z, b, v, w, strict=True)
        ]
        rs = sqrtup(Q(dot(rem, rem), 4 * GRID**2 * S**2 * n**3))
        r = rs + ETA * (nz + 3 * norm)
        # max absolute defect in 2 W^T z = e_i - a_i 1 / total at this center.
        vz = dot(v, z)
        errors = []
        for l, cycles in enumerate(maps):
            b = vz - sum((v[s] - v[t]) * (z[s] - z[t]) for s, t in cycles)
            errors.append(Q(b * n - a.p[l] * vz, n * n) + Q(a.A[i], a.data.total) - int(i == l))
        e = max(map(abs, errors)) + 6 * ETA * nz
        if max(e, r, dz) < Q("1e-30"):
            break
        root = float(n) ** 0.5
        corr = -cg(a.H, float(a.rho), a.vec, np.array(rem, float) / (2 * GRID * S * n * root))
        # Correct W^T z and the linear equation together using the inverse proposal.
        w = a.vec[a.data.perm] - (np.array(a.p, float) / n)[:, None] * a.vec
        dy = -gauge(a.y, a.a, j).T @ (np.array(errors, float) + w @ corr)
        d0 = corr + dy @ a.x - a.vec * float(Q(vz, n))
        y = [h + round(float(t) * GRID) for h, t in zip(y, dy, strict=True)]
        z = [h + round(float(t) * root) for h, t in zip(z, d0, strict=True)]
    else:
        raise ArithmeticError(("residuals", i, float(e), float(r), float(dz)))
    require(y[j] == 0, "gauge correction")
    require(max(e, r, dz) < Q("1e-30"), "dual residuals")
    return [Q(x, GRID) for x in y], z, up(norm), up(nz), up(dz), up(r), up(e)


def witness(a, s):
    """Make 41 prescribed mean values match the near face."""
    k = a.data.k
    i = high(k)
    f, j = pair(k, s)
    factor = s if k else -1
    aim = [int(-s * np.sign(x)) for x in gauge(a.y, a.a, j)[i]]
    aim[f], aim[j] = factor, 0
    b = a.move(aim, j)
    require(b.dist <= EPS, "feasible")
    return b, f, j, aim
