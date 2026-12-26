"""Enclose the surface limits and two one-sided profiles for the 9 km shell.

No derivative is taken of a truncated series. Each polynomial, including
its constant ball, encloses values pointwise throughout the panel.
dainuofei with OpenAI Codex (GPT-6). CC BY 4.0. See stability.md.
"""

from enclose import HIGH, LOW, SCALE, D, W, X, enclose
from flint import arb, arb_poly, arb_series, ctx, fmpq


def show(text, num):
    assert num.rad() < arb("1e-32"), (text, num)
    print(text, num.str(22))


def reciprocal(p):
    """Certify an approximate polynomial reciprocal on [0,1]."""
    q = arb_poly((1 / arb_series(p, prec=80)).coeffs())
    rem = sum(c.abs_upper() for c in (1 - p * q).coeffs())
    assert rem < 1
    return q + arb(0, sum(c.abs_upper() for c in q.coeffs()) * rem / (1 - rem))


def angular():
    return -2 * (5 / (4 * arb.pi())).sqrt() / 7


def outer(rho, left):
    b = arb(HIGH)
    out = rho[0] * (b / left).log()
    for i in range(1, len(rho)):
        out += rho[i] * (b**i - arb(left) ** i) / i
    return out


def shell(rho, left, right, r):
    """Return Q, r Q' from the imposed shell, and its local indicator."""
    c = fmpq(-3, 5)
    if right <= LOW:
        q = r**2 * (c * outer(rho, LOW))
        return q, 2 * q, False
    inner = (rho * X**4).integral()
    ri = reciprocal(r)
    if left >= HIGH:
        q = ri**3 * (c * (inner(HIGH) - inner(LOW)))
        return q, -3 * q, False
    assert LOW <= left < right <= HIGH
    x = arb((right - left) / left)
    assert 0 < x < 1
    # -log(1+x*z) plus its uniform majorant remainder
    ln = arb_poly([arb(0, x**81 / (81 * (1 - x)))] + [(-x) ** j / j for j in range(1, 81)])
    b = rho[0] * ln + outer(rho, left)
    for i in range(1, len(rho)):
        b += (left**i - r**i) * (rho[i] / i)
    lo = (arb_poly(inner)(r) - inner(LOW)) * ri**3 * c
    hi = b * r**2 * c
    return lo + hi, 2 * hi - 3 * lo, True


def columns(poly, initial):
    y, tail = poly
    n = y[0].nrows()
    ps = [(m * initial).tolist() for m in y]
    for j in range(2):
        extra = arb(0, tail * sum(row[j].abs_upper() for row in initial.tolist()))
        yield [arb_poly([m[i][j] for m in ps]) + extra for i in range(n)]


def panel(layer, left, right, poly, initial, src):
    _, _, rho, vp, vs, mass = layer
    r = arb_poly([left, right - left])
    d, dr, p, s = [arb_poly(t)(r) for t in (rho, rho.derivative(), vp, vs)]
    q, dq, inside = shell(src, left, right, r)
    k = arb.pi() * D
    w = arb.pi() * W
    p2, pinv = p**2, reciprocal(p**2)

    def field(sol):
        # dU below is r times the radial derivative. div is r*div.
        if vs.is_zero():
            u, z, v, grad = sol
            div = pinv * k * (arb_poly(mass)(r) * reciprocal(r) * u + r**2 * (z - v * w))
            shear = None
        else:
            u, z, t, f, v, b = sol
            grad = f - 3 * d * u
            div = pinv * (SCALE * t * reciprocal(d) + 2 * s**2 * (2 * u - 6 * v))
            shear = SCALE * b * reciprocal(d * s**2) if inside else None
        return u, v, z, grad, div, div - 2 * u + 6 * v, shear

    (u, v, z, grad, div, du, shear), (U, V, Z, Grad, Div, dU, Shear) = map(
        field, columns(poly, initial)
    )
    # Integration by parts in every region, retaining both endpoint terms.
    a, b = u * dq + 3 * v * q, U * dq + 3 * V * q
    flux = r * d * (U * a + u * b)
    vol = (2 * d * Div + r * dr * U) * a + (2 * d * div + r * dr * u) * b
    grav = ((right - left) * vol.integral()(arb(1)) + flux(arb(0)) - flux(arb(1))) / 2
    if not inside:
        return grav, arb(0)
    # Explicit density and both moduli. h = (6+6-6)/2 = 3.
    g = arb_poly(mass)(r) * reciprocal(r) ** 3
    den = (
        (3 * d - 4 * g) * u * U
        + fmpq(9, 2) * g * (v * U + V * u)
        + grad * U
        + Grad * u
        + 3 * (z * V + Z * v)
        - w * (u * U + 3 * v * V)
    )
    strain = du * dU + fmpq(3, 2) * shear * Shear + 2 * u * U - 6 * v * U - 6 * V * u + 6 * v * V
    elastic = ((p2 - 2 * s**2) * div * Div + 2 * s**2 * strain) * (1 / k)
    direct = -(d * (r**2 * den + elastic)).integral()(arb(1)) * (right - left)
    return grav, direct


def shape(sign, r, rho, vp, q, solid, fluid):
    d = rho(r)
    w = arb.pi() * W
    p = angular() * sign * 3 * r**3 * d * q / 2
    u, U = solid[0, 0], solid[0, 1]
    cs = p * (u * solid[4, 1] + U * solid[4, 0])
    cf = p * (u * fluid[2, 1] + U * fluid[2, 0])
    load = -p * u
    gamma = 6 * vp(r) ** 2 / (D * arb.pi() * r**2 * w)
    tau = 15 / (4 * (gamma - 6))
    d0, e0 = (1 + tau) / 3, (1 + 2 * tau) / 6
    delta = (d0 * d0 - e0 * e0).sqrt()
    ratio = -e0 / (d0 + delta)
    f0 = -load / (6 * d * w * r**2 * delta)
    fun = arb_poly([1, ratio - 1 + 4 * tau * (1 + ratio), -4 * tau * (1 + ratio)])
    norm2 = 6 * r**2 * f0**2 * (fun**2).integral()(arb(1)) / (1 - ratio**2)
    for tag, x in [
        ("U", u),
        ("U adjoint", U),
        ("load", load),
        ("profile integral", -load / (6 * d * w * r**2)),
        ("radial jump", -load / (d * w * r**3)),
        ("gamma", gamma),
        ("node ratio", ratio),
        ("scaled endpoint", f0),
        ("scaled L2", norm2.sqrt()),
        ("solid pairing", cs),
        ("liquid pairing", cf),
    ]:
        show(tag, x)
    return cs, cf, norm2, ratio


def main(argv=None):
    rows, series, (sa, fa, fb, sb, surf, c) = enclose(argv)
    ctx.cap = 90
    src = next(t[2] for t in rows if t[0] <= LOW < HIGH <= t[1])
    grav = direct = arb(0)
    a, b, d, vp, *_ = rows[1]
    for layer, left, right, poly, end in series:
        if not left:
            vec = c
        if left == a:
            vec = fa
        if left == b:
            vec = sb
        g, k = panel(layer, left, right, poly, vec, src)
        grav += g
        direct += k
        vec = end * vec
        for edge, ref in [(a, sa), (b, fb), (1, surf)]:
            if right == edge:
                assert vec.overlaps(ref)
    q = -3 * outer(src, LOW) / 5
    show("q", q)
    show("surface U", surf[0, 0])
    print("Inner boundary")
    sa, fa, na, _ = shape(-1, a, d, vp, q, sa, fa)
    print("Outer boundary")
    sb, fb, nb, ratio = shape(1, b, d, vp, q, sb, fb)
    print("Both boundaries")
    gap = sa + sb
    free = angular() * (grav + direct)
    tied0 = free + fa + fb
    tied1 = tied0 - gap
    show("scaled L2", (na + nb).sqrt())
    show("top four fraction", nb * (1 - ratio**8) / (na + nb))
    show("solid gap", gap)
    show("fluid gap", fa + fb)
    show("matching ratio", (fa + fb) / gap)
    show("direct", angular() * direct)
    show("gravity", angular() * grav)
    show("free", free)
    show("tie 0", tied0)
    show("tie 1 / solid", tied1)
    assert na > 0 and nb > 0 and 0 < gap and free < tied1 < tied0 < 0
    return (fa + fb) / gap, free


if __name__ == "__main__":
    main()
