"""Secondary checks on all six fields and every final integer matrix.

The certificate is reassembled with the main modules. The gradient calculation
and interval elimination below use different formulas. The local inequality
is tested on uncompressed coordinates, without replaying its rounding scheme.
These tests share the upstream geometry and the CR coefficient assembly.
"""

import argparse
import json
from collections import defaultdict

from inputs import HERE, SCALE, Q, configure, trials


def interval_index(mat, n, extra=150, leading=0):
    """Enclose the exact Schur updates instead of subtracting matrix row charges.
    Intervals are in integer units of 2^(-84-extra); quotient units use
    2^(-84-extra) as well. No assumption on pivot signs or sparsity after fill.
    """
    bits = 84 + extra
    graph = [{} for i in range(n)]
    for (i, j), v in mat.items():
        assert type(v) in (int, Q) and 0 <= i <= j < n
        num, den = v.numerator << extra, v.denominator
        a = (num // den, -((-num) // den))
        graph[i][j] = a
        graph[j][i] = a
    zero = (0, 0)
    remaining = set(range(n))
    neg = 0
    worst = Q(0)
    while remaining:
        # Recompute degrees on the current interval graph. An alternative
        # deterministic tie order permutes labels by the low bits of a product.
        k = min(remaining, key=lambda i: (i >= leading, len(graph[i]), (i * 39133 + 11) % 65536))
        remaining.remove(k)
        col = graph[k]
        l, h = col.pop(k, zero)
        assert h < 0 or l > 0, ("pivot not certified", n, k, len(remaining), l, h)
        neg += int(h < 0)
        worst = max(worst, Q(h - l, min(abs(h), abs(l))))
        links = list(col.items())
        for i, _ in links:
            del graph[i][k]
        for u, (i, (a, b)) in enumerate(links):
            # Interval for the multiplier, outward on each endpoint.
            p = [(x << bits) // y for x in (a, b) for y in (l, h)]
            lo, hi = min(p), max(p) + 1
            for j, (c, d) in links[u:]:
                s, t = graph[i].get(j, zero)
                q = (lo * c, lo * d, hi * c, hi * d)
                left = s + ((-max(q)) >> bits)
                right = t - (min(q) >> bits)
                assert left <= right
                if left == right == 0:
                    graph[i].pop(j, None)
                    graph[j].pop(i, None)
                else:
                    graph[i][j] = graph[j][i] = (left, right)
        graph[k] = None
    return neg, worst


def gradient_control(field, est):
    """Full 960-copy integer differences, no sign pooling or basis gradients."""
    from geometry import grid
    from mesh import triangles
    from topology import charts

    checked = 0
    for f, tt in enumerate(triangles()):
        # For each node, gather all values across the lifted torus.
        data = list(zip(*(field[k] for k in charts if charts[k][0] == f), strict=True))
        assert len(data) == 441
        assert len(data[0]) == (192 if f == 2 else 384)
        assert (
            sum(max(map(abs, field[k])) ** 2 for k in charts if charts[k][0] == f)
            == 4 * SCALE**2 * est.sup[f]
        )
        for t, r in zip(tt, est.groups[f], strict=True):
            i, j, k = sorted(t.v)
            pairs = [(i, j), (j, k), (i, k)]
            a, b = next((x, y) for x, y in pairs if y - x == 21)
            c, d = next((x, y) for x, y in pairs if y - x == 1)
            width = grid[b // 21] - grid[a // 21]
            height = grid[d % 21] - grid[c % 21]
            xx = xy = yy = 0
            for w, x, y, z in zip(data[b], data[a], data[d], data[c], strict=True):
                dx, dy = w - x, y - z
                xx += dx * dx
                xy += dx * dy
                yy += dy * dy
            assert width * height == 2 * t.area
            factor = Q(1, 8 * SCALE**2)
            assert r.Z == (factor * xx * height / width, factor * xy, factor * yy * width / height)
            checked += 1
    assert checked == 2400


def run():
    import audit_local
    import budgets
    import comparison
    import coons
    import cr
    import geometry
    import projected
    import trial
    from check_m import digest
    from topology import SECTORS, M, read_field, sector

    cert = json.loads((HERE / "certificate.json").read_bytes())
    todo = {}
    for label, item in cert.items():
        if isinstance(item, dict) and "inertia" in item:
            data = item["inertia"]
            if "order" in data:
                todo[label] = data
            else:
                for s, v in data.items():
                    todo[label + " " + s] = v
    assert len(todo) == 41 and cert["scale_bits"] == 84
    done = defaultdict(int)

    def inspect(t, lam, pen, reps, result):
        audit_local.check(t, lam, pen, reps, result, interval_index)
        done["local"] += 1

    def compress(t, lam, pen, reps=None, trace="all"):
        result = cr.compress(t, lam, pen, reps, trace)
        inspect(t, lam, pen, reps, result)
        return result

    def check(label, ws, loc, parity=None):
        mat, n, r = cr.assemble(ws, loc)
        audit_local.check_assembly(label, ws, loc, mat, n, r, parity)
        row = todo.pop(label)
        assert (n, r, digest(mat)) == (row["order"], row["auxiliary"], row["matrix_sha256"])
        neg, worst = interval_index(mat, n)
        assert neg == row["negative_pivots"] and neg - r == row["net"]
        # Count the negative index of the full auxiliary compression too.
        start = n - r
        aux = {(i - start, j - start): v for (i, j), v in mat.items() if i >= start}
        m, aux_worst = interval_index(aux, r)
        assert m == r
        print(
            "Interval",
            label,
            n,
            "neg / aux",
            neg,
            r,
            "maximum relative pivot width",
            geometry.fmt(max(worst, aux_worst)),
        )
        done["matrices"] += 1

    mom, cost = geometry.verify()
    base = cr.base(mom, cost, Q(".19"))
    for name, lev, p in [
        ("count234", "2.35", 6),
        ("count2099", "2.109", 6),
        ("count3786", "3.8", 7),
    ]:
        loc = cr.coarse(base, Q(lev), p)
        for t, mat in zip(base.loc, loc.matrices, strict=True):
            inspect(t, Q(lev), p, None, mat)
        for s in SECTORS:
            check(name + " " + s, sector(M, s), loc)
    metrics = coons.allmetrics(8, 32)
    caps = projected.planar(32)
    loc, _ = comparison.uniform(mom, cost, metrics, Q("2.31"), 8, compress=compress)
    for s in SECTORS:
        check("count2295 " + s, sector(M, s), loc)
    table = trials()
    A = (".2", "1", "8", ".5")
    B = (".14", ".6", "5", ".52")
    # These are the threshold choices printed in the proof.
    cases = [
        ("+-+", 1, 0, ("1.965", A), ("1.978", A)),
        ("++-", None, 0, ("2.098", B), ("2.105", B)),
        ("+--", -1, 0, ("2.160", A), ("2.1855", (".28", "1.7", "11", ".52"))),
        ("-++", None, 8, None, ("2.31", B)),
        ("-+-", -1, 0, None, ("2.416", (".2", ".85", "6", ".46"))),
        ("+++", None, 8, None, ("2.470", B)),
    ]
    for s, par, p, first, last in cases:
        T, _ = read_field(table, s)
        est = trial.basic(T, None, center_only=True)
        gradient_control(T, est)
        done["fields"] += 1
        ws = sector(M, s, par)
        trial.refine(est, metrics)
        if first is not None:
            lev, params = first
            loc, _ = comparison.calibrated(
                mom, cost, metrics, est, Q(lev), ws, T, *map(Q, params), pen=p, compress=compress
            )
            check("lower " + s, ws, loc, par)
        budgets.refine_budget(est, metrics, caps)
        lev, params = last
        loc, _ = comparison.calibrated(
            mom, cost, metrics, est, Q(lev), ws, T, *map(Q, params), pen=p, compress=compress
        )
        label = "lower " if s in ("-+-", "+++") else "strong lower "
        check(label + s, ws, loc, par)
    assert not todo and done == {"fields": 6, "matrices": 41, "local": 39}
    print(
        "PASS six full-box gradient calculations, 39 local form differences and 41 assembly and interval inertia checks"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    configure(parser.parse_args().input)
    run()
