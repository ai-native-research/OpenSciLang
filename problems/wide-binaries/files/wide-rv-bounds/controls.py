"""Analytic RV controls. No input data or random numbers.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

from types import SimpleNamespace

from model import FREE, A, Region, difference, dot, m, minimum, need, stars


def check(a):
    s, c = a.sh, a.ch
    z = A(0)
    one = A(1)
    radius = (-one, one)
    fixed = (one, one)
    u = (-2 * s, z, -2 * c)

    # At mean=1, difference=2, both residuals would vanish. These values
    # cannot coexist in [-1,1]^2. The optimum has v2=1 and v1=-cos(2h).
    def verify(v, reg, target):
        out = minimum(a, v, reg)
        need(abs(dot(out, out) - target) < A("1e-30"), "analytic minimum")

    verify(u, FREE, 0)
    verify(u, Region(left=(z, z)), 0)
    verify(u, Region(right=fixed), (2 * s * c) ** 2)
    verify(u, Region(left=radius, right=radius), (2 * s * c) ** 2)
    verify(u, Region(diff=(-2 * one, 2 * one)), 0)
    verify(u, Region(left=fixed, right=fixed), 4 * c**2)
    verify(u, Region(left=(-one, -one), right=fixed), 4 * s**2)
    # Relative velocity zero for a shared 3D translation after projection.
    v1, v2 = A(31), A(-19)
    moving = (-s * (v1 + v2), z, -c * (v2 - v1))
    verify(moving, stars(((v1, one), (v2, one)), 0, 0), 0)
    # Opposite star order reverses the sum-axis component. The norm is invariant.
    p = ((A(7), one), (A(-3), A(2)))
    v = (s * 12, A(3), -c * 7)
    w = minimum(a, v, stars(p))
    verify((v[0], -v[1], -v[2]), stars(p[::-1]), dot(w, w))
    verify((z, A(2), A(4) * c), Region(diff=radius), 4 + 9 * c**2)
    # Equal errors cancel at rho=1, double at -1, grow by sqrt(2) at 0.
    for rho, width in ((1, A(1)), (-1, A(7)), (0, A(1) + 3 * A(2).sqrt())):
        l, h = difference(((A(10), one), (A(10), one)), rho).diff
        need(abs(h - width) + abs(l + width) < A("1e-30"), "correlated ellipse")
    need(difference((None, p[0])) == FREE, "missing measurement")
    # A strictly common shift leaves the difference untouched.
    q = tuple((x + 1000, y) for x, y in p)
    need(difference(p).diff == difference(q).diff, "offset")


if __name__ == "__main__":
    m.constants(192)
    for s in (A(3) / 5, A(1) / 40000):
        check(SimpleNamespace(sh=s, ch=(1 - s**2).sqrt()))
    print("analytic projection, rectangle, single star, swapping, rho and offset controls passed")
