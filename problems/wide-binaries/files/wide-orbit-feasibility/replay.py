"""Replay the positive witnesses without running any optimization.
Also check symmetry, zero and nonzero velocity controls and intersections of sets.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import csv
from collections import Counter

import cartesian as c
import orbit as m
from orbit import HERE, A, need


def table(name):
    with (HERE / (name + ".csv")).open(encoding="ascii") as f:
        return list(csv.DictReader(f))


def point(r):
    return tuple(A(float.fromhex(r[k])) for k in ("x", "y", "b1", "c1", "b2", "c2", "f1", "f2"))


def close(a, b):
    need(abs(a - b) < A("1e-27"), (a, b))


def tests():
    # Same barycentric velocity in two lines separated by 2h.
    h = A(1) / 1000
    p = A(8)
    q = A(9)
    g = A(8)
    speed = A(40)
    a = (-h, A(0), p, speed * h.sin() * p / m.K, A(0), g)
    b = (h, A(0), q, -speed * h.sin() * q / m.K, A(0), g)
    f, d, r, v, u = c.check((a, b), None)
    close(f, 0)
    close(v, speed * h.cos())
    close(u, 0)
    close(d, (p - q) / (p + q) * h.cos() / h.sin())
    close(r, m.D0 * ((1 / p - 1 / q) ** 2 + 4 * h.sin() ** 2 / (p * q)).sqrt())
    g0 = c.check((a, b), 0)[0]
    g1 = c.check((a, b), 20)[0]
    need(g0 > g1 > 0, "radial cap")
    close(g1 / g0, (1 - 20 / v) ** 2)
    # Add motion normal to the two sight lines. Free RV cannot remove it.
    b = (*b[:4], q / m.K, g)
    f, d, r, v, u = c.check((a, b), None)
    close(f, r / (4 * m.V0 * m.light(g)))
    # Translating both longitudes and reversing star order cannot change energy.
    rev = [(s[0] + 2, *s[1:]) for s in (b, a)]
    f2, d2, r2, v2, u2 = c.check(rev, None)
    for left, right in zip((f, d, r, v, u), (f2, -d2, r2, v2, -u2), strict=True):
        close(left, right)
    print("Cartesian controls passed")


def simple(a):
    """One global bound with no interval splitting. Main model only."""
    l, r = a.l, a.r
    p, q = l.p, r.p
    hi, hj = p + 5 * l.e, q + 5 * r.e
    gap = (abs(p - q) - 5 * a.e).max(A(0))
    transverse = m.D0 * a.sh * (1 / hi + 1 / hj)
    depth = m.D0 * a.ch * gap / (hi * hj)
    rho = m.norm(transverse, depth)
    M = m.light(l.mag(p - 5 * l.e, 5)) + m.light(r.mag(q - 5 * r.e, 5))
    escape = (2 * m.V0 * A(11) / 10 * M / rho).sqrt()

    def length(t):
        return m.dot(t, t).sqrt()

    def bound(w):
        def coef(s):
            return tuple(m.dot(w, v) for v in (s.g0, s.a, s.b, s.c))

        u, *x = coef(l)
        v, *y = coef(r)
        const = abs(p * v - q * u)
        linear = 5 * length(
            (l.e * v - q * x[0], -q * x[1], -q * x[2], p * y[0] - r.e * u, p * y[1], p * y[2])
        )
        quadratic = A(25) / 2 * (l.e * length(y) + r.e * length(x))
        out = (
            (const - linear - quadratic).max(A(0)) / (hi * hj) - 100 * a.sh * abs(w[0])
        ) / length(w)
        return out, const, linear, quadratic

    axes = [
        (A(1), A(0)),
        (A(0), A(1)),
        tuple(p * y - q * x for x, y in zip(l.g0, r.g0, strict=True)),
    ]
    tests = [bound(v) for v in axes]
    if a.i == 445339:
        z, nom, lin, quad = tests[0]
        need(z > A("0.228") and escape < A("0.083") and depth > 216993, "slow pair")
        print(
            "row",
            a.i,
            "gap, depth, escape, speed, constant, linear, quadratic:",
            *map(float, (gap, depth, escape, z, nom, lin, quad)),
        )
    return any(t[0] > escape for t in tests)


def run():
    m.constants(224)
    tests()
    spec = {
        r["model"]: (
            int(r["radius"]),
            A(int(r["mass_tenths"])) / 10,
            int(r["abs_rv"]) if r["abs_rv"] else None,
            int(r["abs_D"]) if r["abs_D"] else None,
        )
        for r in table("counts")
    }
    results = table("results")
    witnesses = table("witnesses")
    w = {(z["row1"], z["model"]): point(z) for z in witnesses}
    depths = {z["row1"]: z for z in table("depth")}
    need(len(w) == len(witnesses) and len(depths) == 4 and len(spec) == 18, "tables")
    used = Counter()
    too_far = {k: 0 for k in (3, 5, 8)}
    disagreement = {k: set() for k in (3, 5, 8)}
    old, new, plane = set(), set(), set()
    easy = set()
    bright, faint = A(20), A(0)
    for (r, z), t in zip(m.data(), results, strict=True):
        a = m.Pair(r, z)
        i = r["row1"]
        need(t["row1"] == i, "row id")
        for star in (a.l, a.r):
            bright = bright.min(star.bright)
            faint = faint.max(star.faint)
        for k in too_far:
            need(abs(a.d0) > k or abs(a.d0) < k, "strict cut")
            if abs(a.d0) > k:
                too_far[k] += 1
                if t[{3: "r3plus", 5: "main", 8: "r8plus"}[k]] == "N":
                    disagreement[k].add(i)
        if simple(a):
            easy.add(i)
        if int(t["old_lower"]):
            old.add(i)
        if t["main"] == "N":
            new.add(i)
        if t["same"] == "N":
            plane.add(i)
        if i in depths:
            record = depths[i]
            pt = point(record)
            b = int(record["D_excluded_through"])
            cost, worst, state = c.native(r, a, pt)
            mass, d, rho, _, _ = c.check(state, 50)
            need(mass < A(11) / 10 and cost < 25 and b < abs(d) < b + 1 and rho > 356000, "depth")
            used["depth"] += 1
        origin = {}
        for name, (R, F, V, D) in spec.items():
            kind = t[name]
            used[kind] += 1
            if kind == "N":
                continue
            if kind == "Z":
                pt = (A(0),) * 8
            else:
                need(kind == "W", kind)
                pt = w.pop((i, name))
            if kind == "Z" and V in origin:
                cost, worst, mass, d, rho = origin[V]
            else:
                cost, worst, state = c.native(r, a, pt)
                mass, d, rho, _, _ = c.check(state, V)
                if kind == "Z":
                    origin[V] = (cost, worst, mass, d, rho)
            need(cost < R * R and worst < R and mass < F, (i, name))
            if D == 0:
                need(pt[1] == 0, "equal parallax")
                close(d, 0)
            elif D is not None:
                need(abs(d) < D, "depth restriction")
    need(not w and plane - new == set(depths) and used["depth"] == 4, "coverage")
    need(easy <= new, "simple certificate")
    print("No subdivision required by the simple bound", len(easy), "out of", len(new))
    print(used)
    print("Independent coordinate envelope on M_G", float(bright), float(faint))
    for k, count in too_far.items():
        print(
            "R, common parallax impossible, also excluded at factor 1.1 and V=50:",
            k,
            count,
            len(disagreement[k]),
        )
    print("Old, new, both:", len(old), len(new), len(old & new))
    print("Only old:", sorted(old - new, key=int))
    print("Only new:", sorted(new - old, key=int))


if __name__ == "__main__":
    run()
