"""Enclose both signs near a feasible anchor. All decisions after proposal use rationals.
dainuofei, CC BY 4.0.
"""

from line import EPS, ETA, GRID, I, Q, S, apply, decimal, dot, high, require, sqrtup, up


def distance(T, h, gap):
    den = 2 * gap - T - T * h
    require(T < gap and den > 0, "gap")
    return sqrtup(T * h / den)


def deviation(T, L, h, gap, totals):
    """Bound ||xi - sum z_i u_i||, u=2W^T xi."""
    m, _n, r, e = totals
    U = h + L * L * (1 + h)
    b = T * L + U * r
    c = (T + U * m) * U * e / 2
    return up((b + sqrtup(b * b + 4 * gap * c)) / (2 * gap))


def residual(T, L, h, totals):
    m, n, r, e = totals
    return up((1 + h) * m * L**2 + 2 * (n * T + r) * L + e * T)


def second(a, lines, i, j, f):
    """Absolute curvature coefficient along the second unlocked coordinate."""
    y, z, m, n, d, _, _ = lines[i]
    v = [line[0][f] for line in lines]
    mv = sum(map(abs, v))
    aj, af = a.A[j], a.A[f]
    require(aj > 0, "positive pivot")
    zf, zj = lines[f][1], lines[j][1]
    x = [aj * b - af * c for b, c in zip(zf, zj, strict=True)]
    nx = sqrtup(Q(dot(x, x), a.n * aj**2))
    dx = lines[f][4] + Q(abs(af), aj) * lines[j][4]

    def term(p, v, u, scale):
        coeff = [int(q * GRID) for q in p]
        require(all(GRID * r == c for r, c in zip(p, coeff, strict=True)), "scale")
        # <v, sum p_i(B_i-Ctrial_i)u> with the supplied integer normalization.
        delta = a.n * sum(coeff) - dot(coeff, a.p)
        val = delta * dot(v, u) - a.n * dot(v, apply(u, a.data.maps, coeff))
        return Q(val, 2 * GRID * a.n**2 * scale)

    main = term(y, x, x, aj**2) + 2 * term(v, z, x, aj)
    error = m * (2 * nx * dx + ETA * nx**2) + 2 * mv * (d * nx + n * dx + ETA * n * nx)
    return up(abs(main) + error), nx


def unique(a, i, j, f, T, L, lines, cols):
    y = lines[i][0]
    total = Q(a.data.total, S)
    G = a.gap - 3 * T
    require(G > 0 and T > 0, "pair")
    kappa = []
    for _, _, m, n, _, r, e in lines:
        dr = r + T * n + 2 * m * L
        de = e + 4 * n * L + T / total
        kappa.append(up(de + dr / G + 2 * T * (m / (2 * G**2) + n / G)))
    K = sum(kappa)
    require(K < 1, "invertible")
    ratio = max(kappa[i] * cols[q] / ((1 - K) * abs(y[q])) for q in I if q != j)
    require(ratio < 1, "monotone")
    slack = EPS - abs(a.err[j]) - ETA - L
    require(slack > 0, "spare")
    sep = Q(a.offset[i] - max(abs(a.offset[q]) for q in I if q != i), S) - T
    require(sep > 0, "single winner")
    if a.data.k == 0:
        require(a.err[f] + 2 * (L + ETA) < a.err[j], "left")
    print("  uniqueness: distance <=", decimal(T, 26), "tan <=", decimal(L, 28))
    print(
        "  K <=",
        decimal(K, 19),
        "ratio <=",
        decimal(ratio, 13),
        "lead >=",
        decimal(sep, 13, lower=True),
        "slack >=",
        decimal(slack, 15, lower=True),
    )


def refine(a, f, j, aim, s, lines):
    d = a.data
    k = d.k
    i = high(k)
    R = [q for q in I if q not in (f, j)]
    y, _, m, n, _, r, e = lines[i]
    require(all(x[0][j] == 0 for x in lines), "gauge")
    require(all(abs(aim[q]) == 1 and s * y[q] * aim[q] < 0 for q in R), "face")
    require(a.dist <= EPS, "anchor")
    totals = [sum(line[k] for line in lines) for k in (2, 3, 5, 6)]
    aj, af = a.A[j], a.A[f]
    require(aj > 0 and af > 0, "free entries")
    weights = [Q(v, S) for v in a.A]
    # Approximate support points. Only need upper bounds on the distance to each face.
    sigma = max(up(EPS - aim[q] * a.err[q] + ETA) for q in I if q != j)
    require(0 <= sigma <= Q("2e-34"), "margin")
    priced = s * y[f] * aim[f] < 0
    require(aim[j] == 0 and abs(aim[f]) == 1 and (priced or s == -1), "signs")

    # For any w >=0, apply to the 40 constrained coordinates
    # sum w_i |q_i| <= sum w_i sigma + max_i(w_i/|y_i|) D.
    def price(w):
        alpha = up(sigma * sum(w[q] for q in R))
        beta = up(max(w[q] / abs(y[q]) for q in R))
        return lambda D: up(alpha + beta * D)

    cols = [sum(abs(row[0][u]) for row in lines) for u in I]
    col = price(cols)
    hold = price([abs(v) for v in weights])
    sizes = [line[3] + abs(Q(a.A[q], aj)) * lines[j][3] for q, line in enumerate(lines)]
    proj = price(sizes)
    extra = sum(sizes)
    curv, N = second(a, lines, i, j, f)
    print(
        f"  s={s:+d}  f={f}  j={j}  priced={priced}  curvature <=",
        decimal(curv, 4),
        "N <=",
        decimal(N, 5),
    )
    g = a.gap
    h = 2 * EPS
    T = up(d.T + a.tau)
    L = distance(T, h, g)
    D = up(2 * EPS * m)
    F = h
    gain = T + D
    gaps = EPS + a.err[j] + ETA, EPS - a.err[j] + ETA  # -d_j, +d_j
    gaps = tuple(up(q) for q in gaps)
    for _ in range(32):
        before = (T, L, D, F, gain)
        L = min(L, distance(T, h, g))
        h = min(h, L)
        lin = residual(T, L, h, totals)
        lin_i = residual(T, L, h, (m, n, r, e))
        rem = up(lin + col(D))
        xi_err = up(deviation(T, L, h, g, totals) + proj(D) + extra * (1 + h) * L * L)
        # b <= -delta . q <= T h, independently also b <= T L/2.
        b = T * min(h, L / 2)
        quad = up(
            curv * F**2
            + m * ((L + N * F) * xi_err + h * L**2)
            + 2 * n * (T * xi_err + rem * N * F + b * L)
            + 2 * r * L
            + e * T
        )
        gain = min(gain, up(m * sigma + min(lin_i, quad) + (0 if priced else abs(y[f]) * F)))
        D = min(D, gain)
        if priced:
            F = min(F, up(gain / abs(y[f]) + sigma))
        # 0 <= sum a_i q_i <= T h; |q_f| may be one-sided near a corner.
        lo = min(up(EPS + a.err[f] + ETA), up((weights[j] * gaps[1] + hold(D)) / weights[f]))
        hi = min(
            up(EPS - a.err[f] + ETA), up((T * h + weights[j] * gaps[0] + hold(D)) / weights[f])
        )
        if k == 0 and s == 1:
            # Reflect left-right so the f mean is <= the j mean.
            require((i, f, j) == (3, 14, 25) and d.csv[f] == d.csv[j], "reflection")
            hi = min(
                hi,
                up(
                    (T * h + hold(D) + weights[j] * (a.err[j] - a.err[f] + 2 * ETA))
                    / (weights[f] + weights[j])
                ),
            )
        F = min(F, h, max(lo, hi))
        T = min(T, up(rem + cols[f] * F))
        L = min(L, up(xi_err + N * F))
        if before == (T, L, D, F, gain):
            break
    origin = s * Q(a.offset[i], S)
    upper = up(origin + gain, 10**32)
    require(0 < origin <= upper and (s < 0 or upper - origin < Q("3e-30")), "precision")
    print("  range", decimal(origin, lower=True), decimal(upper))
    if s == 1:
        unique(a, i, j, f, T, L, lines, cols)
    return origin, upper
