"""One-sided, scaled implicit differentiation at the five terminal intervals.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See proof.md and README.md.
Use the frame, exponent and scaled polar fields of Jeong's pinned C1 program.
No Taylor derivatives of the terminal path or readymade Robin bounds are used.
"""

import json
import sys
from fractions import Fraction as F
from pathlib import Path

import arcs
from fetch import CERT
from flint import arb as R
from flint import arb_mat as M

TOP = F(".0043")


def stack(*A):
    return M([r for a in A for r in a.tolist()])


def col(values):
    return M([[x] for x in values])


def end_model(g, c, family, end):
    width = R(2) ** -52
    assert width == g.endpoint() and g.nu > R("1.64")
    # X = (point - endpoint)/d, alpha = d**(nu-1).
    alpha = R(0).union(width ** (g.nu - 1))
    cube = R(-3).union(R(3))
    pieces = ["b", "a"] if family == "48" else [family]
    corners = {}
    normal, P, L = {}, {}, {}
    for name in pieces + (["2"] if family == "48" else []):
        f, c0, c1 = arcs.CORNERS[name]
        corners[name] = m = g.corners[f][(c0, c1)[end]]
        P[name] = M(g.frames[name][:2])
        normal[name] = M(g.frames[name][2:])
        L[name] = M([[m.gu, m.gv]]) * P[name] - normal[name]

    # The last rows are affine plane constraints in physical coordinates.
    if family == "48":
        chord = col(g.U) - col(g.A)
        affine = chord.transpose()
        target = (affine * chord)[0, 0]
    else:
        affine = stack(M([[1, 0, 0]]), M([g.frames[family][1]]))
        target = corners[family].v if family == "12" else g.corners[1][1].v
    rhs = col([0, 0, (1 - 2 * end) * target])
    ref = stack(*(L[name] for name in pieces), affine)
    offset = M(3, len(pieces))
    for i, name in enumerate(pieces):
        offset[i, i] = -corners[name].ic
    slope = ref.solve(offset)
    X = ref.solve(rhs) + alpha * slope * col([cube] * len(pieces))

    panels = [F(x[0]) * F(2) ** x[1] for x in c["tables"][family]]
    a, b = panels[-3:-1] if end else panels[1:3]
    assert arcs.ar(1 - b if end else a) == width
    base = col(g.plane(family, g.tip(family, end)))
    for name, m in corners.items():
        assert all(
            (x - y).contains(0)
            for x, y in zip(g.proj(name, base.entries()), [m.u, m.v, m.h])
        )
    count = 0
    for G, _, Q, _ in arcs.boundary_jets(family, a, b, {}):
        count += 1
        point = [x.eval(R(2 * end - 1) / 2) for x in Q]
        if family != "48":
            point = g.plane(family, [point[0], target * arcs.ar(b if end else a)])
        v0 = (col(point) - base) / width
        assert all(
            t.contains(0)
            for t in (affine * v0 - M(rhs.tolist()[len(pieces) :])).entries()
        )
        join = [
            -(L[n] * v0)[0, 0] / (width ** (g.nu - 1) * corners[n].ic) for n in pieces
        ]
        # At a pure tangent substitution every component would vanish.
        assert all(R("2e-8") < abs(z) < R(".03") for z in join)
        print(
            "seam",
            family,
            end,
            "original amplitudes x 1e12",
            [
                (arcs.floor_ball(z * 10**12, 0), arcs.ceil_ball(z * 10**12, 0))
                for z in join
            ],
        )
        if family == "48":
            # Recover the extra graph amplitude from G-B = N*gap/3.
            shifted = col([x.eval(R(2 * end - 1) / 2) for x in G])
            defect = (normal["2"] * (shifted - col(point)))[0, 0]
            k2 = (3 * defect / width - (L["2"] * v0)[0, 0]) / (
                width ** (g.nu - 1) * corners["2"].ic
            )
            assert abs(k2) < 3
    assert count > 0
    g.deg(1)

    def graph(name, X, idx=None):
        m = corners[name]
        mat = M([[m.xu, m.xv], [m.yu, m.yv]])
        ray = col([m.ax, m.ay])
        feet = P[name] * X
        assert width * sum(abs(z) for z in feet.entries()) < g.knots[0].exp()
        r = mat * feet - alpha * cube * ray
        assert r[0, 0] > 0
        # Raw polar derivatives on an interval, not series coefficients
        # of a moving root. Only the constant term is requested.
        w, dx, dy, dxx, dxy, dyy = [
            a[0] for a in g.scaled(m).fields(g.J([r[0, 0]]), g.J([r[1, 0]]), True)
        ]
        assert abs(w) < 3
        grad = M([[dx, dy]])
        contraction = (grad * ray)[0, 0]
        assert alpha * abs(contraction) < R(".001")
        if idx is not None:
            # Check the simultaneous fixed point of the incident graphs.
            jac = mat * P[name] * slope
            for t in (0, 1):
                jac[t, idx] -= ray[t, 0]
            assert alpha * sum(map(abs, (grad * jac).entries())) < R(".001")
        I = M([[1, 0], [0, 1]])
        W = (I + alpha * ray * grad).solve(mat)
        hess = M([[dxx, dxy], [dxy, dyy]])
        A = m.ic * W.transpose() * hess * W / (1 + alpha * contraction)
        p = M([[m.gu, m.gv]]) + (alpha * m.ic) * grad * W
        return w, p, P[name], A, p * P[name] - normal[name]

    surfaces = [graph(name, X, i) for i, name in enumerate(pieces)]
    A = stack(*(s[-1] for s in surfaces), affine)
    V = A.solve(rhs)

    def bend(s, V):
        Y = s[2] * V
        return (Y.transpose() * s[3] * Y)[0, 0]

    # Physical first derivative and d**(2-nu) times second derivative.
    B = A.solve(col([-bend(s, V) for s in surfaces] + [0] * affine.nrows()))
    if family == "48":
        s = graph("2", X)
        N = normal["2"].transpose()
        gap = (L["2"] * X)[0, 0] + alpha * corners["2"].ic * s[0]
        X = X + N * (gap / 3)
        B = B + N * (((s[-1] * B)[0, 0] + bend(s, V)) / 3)
        V = V + N * ((s[-1] * V)[0, 0] / 3)

    speed = (V.transpose() * V)[0, 0].sqrt()
    assert speed > R(".25") and speed < 1
    cap = R(0)
    for name in corners:
        _, p, F0, H, _ = graph(name, X)
        v = F0 * V
        a = F0 * B
        u, t = v[0, 0], v[1, 0]
        if family == "48":
            assert abs(t) < 4 * abs(u) and (1 - 2 * end) * u * g.chord(name)[0] > 0
            if name == "2":
                assert (1 - 2 * end) * t < 0
            # Along this arm the weld adds a function only of the
            # first coordinate. Recover the whole first row by incidence.
            p[0, 0] = ((normal[name] * V)[0, 0] - t * p[0, 1]) / u
            H[0, 0] = (
                (normal[name] * B - p * a)[0, 0] - (2 * H[0, 1] * u + H[1, 1] * t) * t
            ) / u**2
        else:
            assert (1 - 2 * end) * u < 0
        assert ((F0 * X).transpose() * v)[0, 0] > 0
        assert (normal[name] * V - p * v)[0, 0].contains(0)
        assert (
            (normal[name] * B - p * a)[0, 0] - (v.transpose() * H * v)[0, 0]
        ).contains(0)
        radius = ((F0 * X).transpose() * F0 * X)[0, 0].sqrt()
        hs = sum(abs(r).upper() ** 2 for r in H.entries()).sqrt()
        growth = width ** (g.nu - R("1.64"))
        weighted = hs * growth * radius ** R(".36")
        assert weighted < R(".11764" if arcs.CORNERS[name][0] == 0 else ".17105")
        print(
            " weighted graph Hessian",
            name,
            "upper x 1e9",
            arcs.ceil_ball(weighted * 10**9, 0),
        )
        cap = cap.max(hs)
    top = 2 / R(3).sqrt() * cap * speed * growth * R(".006") ** R(".64")
    print(" density", family, end, "upper x 1e9", arcs.ceil_ball(top * 10**9, 0))
    assert top < R(".00422") < arcs.ar(TOP)


def verify(root, d):
    c = arcs.init(root, d)
    g = arcs.g
    g.deg(1)
    for family, end in [("48", 0), ("48", 1), ("24", 0), ("24", 1), ("12", 1)]:
        end_model(g, c, family, end)
    print("PASS: five terminal bounds, straight rays excluded at the seams")


if __name__ == "__main__":
    root = Path(sys.argv[1])
    verify(root, json.loads(arcs.read_pin(root / CERT, arcs.B_HASH)))
