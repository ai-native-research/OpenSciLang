"""M2 degree-2 radial kernels. See kernels.md for the normalization.

Reuse the verified Taylor operations from the author's tidal-depth
record. No observed tides, downloaded files, or fitted coefficients.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import contextlib
import io
import sys
from dataclasses import dataclass
from itertools import pairwise
from pathlib import Path

from flint import arb, arb_poly, ctx, fmpq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tidal-depth"))
import enclose as ode
from pair import columns, reciprocal

R = ode.RADIUS
CORE = fmpq(3480) / R
NAMES = ("h", "k", "mass", "inertia", "h_gfixed", "h_moduli", "k_moduli", "h_both")


def radius(km):
    return CORE + km / R


def masspiece(poly, left, start, power=2):
    # Returns the value at arbitrary r, matching start on the left.
    q = (3 * poly * arb_poly([0] * power + [1])).integral()
    return q - q(left) + start


@dataclass
class Panel:
    left: object
    right: object
    kernels: list

    def point(self, t):
        return [p(arb(t)) for p in self.kernels]

    def integrate(self, lo, hi):
        # heights in km. Integrate on [lo,hi] intersect this panel.
        low, high = max(lo, self.left), min(hi, self.right)
        if low >= high:
            return [arb(0)] * len(NAMES)

        def val(p):
            q = p.integral()
            delta = self.right - self.left
            return (q(arb((high - self.left) / delta)) - q(arb((low - self.left) / delta))) * delta

        return [val(p) for p in self.kernels]


def integrate(panels, lo, hi):
    return [sum(x) for x in zip(*(p.integrate(lo, hi) for p in panels), strict=True)]


class SolidWave(arb_poly):
    """Only solid mantle panels reach this class."""

    def is_zero(self):
        assert len(self) > 0
        return False


class Transfer:
    def __init__(self, bits=288, degree=80, divisions=24):
        if not __debug__:
            raise ValueError("assertions required")
        ctx.prec = bits
        ctx.cap = 98
        self.degree = degree
        self.divisions = divisions
        self.data = ode.materials()
        for layer in self.data:
            ode.check_positive(layer)
        self.inner = ode.center_series(self.data[0], 200)[0]
        with contextlib.redirect_stdout(io.StringIO()):
            self.fluid = ode.propagate(self.data[1], degree, divisions, [])

    def solve(self, edges=(0, 667), scales=(1,), fixed=False, need=True):
        # Piecewise constant density multiplier on each finite height slab.
        assert len(edges) == len(scales) + 1 and edges[0] == 0 and edges[-1] <= 2891
        heights = [fmpq(x) for x in edges]
        assert all(a < b for a, b in pairwise(heights))
        splits = sorted(set(map(radius, heights[1:])) | {row[1] for row in self.data[2:]})
        start = CORE
        mat = ode.identity(6)
        panels = []
        mass = arb(self.data[1][-1](CORE))
        moment = arb(0)
        for lo, hi, rho, *_ in self.data[:2]:
            moment = masspiece(arb_poly(rho), lo, moment, 4)(hi)
        for stop in splits:
            layer = next(t for t in self.data[2:] if start < t[1])
            assert start < stop <= layer[1]
            factor = next(
                (arb(q) for h, q in zip(heights[1:], scales, strict=True) if start < radius(h)),
                arb(1),
            )
            assert factor > 0
            den = arb_poly(layer[2]) * factor
            speed = 1 / factor.sqrt() if fixed else 1
            vp, vs = [arb_poly(t) * speed for t in layer[3:5]]
            m = masspiece(den, start, mass)
            mass = m(stop)
            moment = masspiece(den, start, moment, 4)(stop)
            row = (start, stop, den, vp, SolidWave(vs), m)
            n = int(((stop - start) * self.divisions / start).ceil())
            h = (stop - start) / n
            for j in range(n):
                a, b = start + j * h, start + (j + 1) * h
                t, _, poly = ode.step(row, a, b, self.degree)
                if need:
                    panels.append((a, b, row, poly, mat))
                mat = t * mat
            start = stop
        assert start == 1
        with contextlib.redirect_stdout(io.StringIO()):
            _, _, _, bottom, surf, _ = ode.match(self.data[1], self.inner, self.fluid, mat)
        love = [mass * surf[0, 0], -surf[1, 0] - 1, mass, moment, surf[0, 0], mass * surf[4, 0]]
        assert all(x.is_finite() for x in love)
        if not need:
            return love, []
        data = []
        accumulated = [arb(0), arb(0)]
        for left, right, row, poly, initial in reversed(panels):
            vals, accumulated = weights(row, left, right, poly, initial * bottom, accumulated, love)
            data.append(Panel((left - CORE) * R, (right - CORE) * R, vals))
        return love, data[::-1]


def weights(layer, left, right, poly, initial, above, love):
    r = arb_poly([left, right - left])
    d, p, s, m = [arb_poly(t)(r) for t in layer[2:]]
    invr = reciprocal(r)
    gravity = m * invr**3
    w = arb.pi() * ode.W
    scale = 1 / (ode.D * arb.pi())
    mu = d * s**2 * scale
    lam = d * p**2 * scale - 2 * mu
    invmu = reciprocal(mu)
    invp = reciprocal(lam + 2 * mu)

    def fields(column):
        u, z, t, f, v, b = column
        du = (ode.SCALE * scale * t - lam * (2 * u - 6 * v)) * invp
        shear = ode.SCALE * scale * b * invmu
        return u, v, z, f, du, du + 2 * u - 6 * v, shear

    forward, radial = map(fields, columns(poly, initial))
    u, v, z, f, du, div, sh = forward
    tail = []
    out = []
    for adj, rest in zip((radial, forward), above, strict=True):
        U, V, Z, F, dU, Div, Sh = adj
        # 3 rho U cancels against the gradient of the potential in
        # each of the two cross terms. Here f = P'+3 rho U.
        cross = -4 * u * U + 6 * (v * U + u * V)
        elastic = lam * div * Div + 2 * mu * (
            du * dU + 3 * sh * Sh + 2 * u * U - 6 * (v * U + u * V) + 30 * v * V
        )
        local = (
            d
            * r**2
            * (gravity * cross + f * U + F * u + 6 * (z * V + Z * v) - w * (u * U + 6 * v * V))
        )
        primitive = (d * invr * cross).integral() * (right - left)
        tail.append(rest + primitive(arb(1)))
        overlying = tail[-1] - primitive
        direct = -local - 3 * d * r**2 * overlying
        out.append((direct - elastic, direct))
    (_, _, gs, _, us, _) = love
    (a, b), (l, t) = out
    gm = 3 * d * r**2
    vals = [
        a * gs + gm * us,
        l * fmpq(3, 5),
        gm,
        gm * r**2,
        a * gs,
        b * gs + gm * us,
        t * fmpq(3, 5),
        b * gs,
    ]
    return [p * (1 / R) for p in vals], tail


if __name__ == "__main__":
    y, ps = Transfer().solve()
    print([x.str(21) for x in y])
    for top in [100, 150, 200, 391, 667]:
        print(top, [x.str(14) for x in integrate(ps, 0, top)])
