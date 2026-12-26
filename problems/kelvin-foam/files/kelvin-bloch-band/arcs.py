"""Compute signed Robin bounds from Jeong's 224 bit branch models.
Contributor: dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
No third-party data or source included. Project Kelvin commit
6cf9bf96f940d0af0a2868072ed8fb23b8de515f, Apache-2.0.
Python 3.12, python-flint==0.9.0, mpmath==1.3.0, NumPy.
See the record for download, run and mathematical assumptions.
"""

import json
import sys
from bisect import bisect_right
from fractions import Fraction as F
from functools import reduce
from hashlib import sha256
from itertools import pairwise
from math import ceil
from pathlib import Path
from time import monotonic

import flint
import mpmath as mp
from flint import arb as R

if not __debug__:
    raise SystemExit("run without -O")
B_HASH = "1a70abe424ed1fc6c62d67a3ddcd033a5ab9e1552e4cf2f7859cec071e2584bc"
# Conservative outward intervals to rederive from the velocity, in the
# original length units. The stored C1 arclength is only a cross-check.
LENGTHS = {
    "48": (".483372", ".483376"),
    "24": (".415771", ".415781"),
    "12": (".586617", ".586619"),
}
CURVE = "research_v2/cert/c1_curves_cert.json"
SUR = "structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json"
LTP = "structures/certificates/s20v2_a15_rect48_y3reg_ltps.json"
MODULES = [
    "research_v2/cert/c1_curves_and_traces.py",
    "research_v2/verify_p8b_interval_pilot.py",
    "experiments/scripts/s20v2_gate20a2a_certify_surrogate.py",
    "experiments/scripts/s20v2_a1_subthreshold_witness.py",
]


def read_pin(path, pin):
    buf = path.read_bytes()
    assert sha256(buf).hexdigest() == pin, path.name
    return buf


def init(root, data):
    global g
    pins = data["pins"]
    for name in MODULES + ["research_v2/p6a_chart_results.json"]:
        read_pin(root / name, pins[name])
    s, l, c = [
        json.loads(read_pin(root / name, pins[name])) for name in (SUR, LTP, CURVE)
    ]
    sys.path[:0] = [str((root / p).parent) for p in MODULES]
    import c1_curves_and_traces as branches
    import s20v2_gate20a2a_certify_surrogate as series

    g = branches
    for k, mod in zip(MODULES, (g, g.pilot, series, series.A1X)):
        assert Path(mod.__file__).resolve() == (root / k).resolve()
    flint.ctx.prec = mp.iv.prec = mp.mp.prec = 224
    flint.ctx.threads = 1
    orbit, test = series.build_exact_ltps_iv(s, l)
    assert test["status"] == "PASS"
    rows = []
    for name, i in g.SITES:
        rows.append(
            [
                (index, [[int(x) for x in bound] for bound in val._mpi_])
                for index, val in orbit[name][i].items()
            ]
        )
    spec = []
    for f in (0, 1):
        parms = series.build_face_ring_spec_arrays(s["ansatz"], f)
        spec.append(
            {k: v.tolist() if hasattr(v, "tolist") else v for k, v in parms.items()}
        )
    g.init(s, spec, rows)
    assert flint.ctx.prec == 224 and flint.ctx.threads == 1
    return c


def ar(x):
    return R(x.numerator) / x.denominator


def floor_ball(x, bits):
    return int((x * (1 << bits)).lower().floor().unique_fmpz())


def ceil_ball(x, bits):
    return -floor_ball(-x, bits)


def weld_guard(k, name, G, base_height, peaks):
    # P4-C Sec. 1. The mask is locally constant along the physical arm.
    # The derivative bounds here apply only on the arm, not on a 2D disk.
    w = g.sym(R(1) / 2)
    u, v, h = g.proj(name, G)
    du = u.eval(w, 1)
    if k == "12":
        # Cannot first return to u12 from below while the derivative
        # is strictly negative there. The last, one-sided model has du<0.
        assert u.eval(w) > g.corners[0][2].u or du < 0
        return
    if k == "24":
        assert du < 0
        return
    assert k == "48" and du * g.chord(name)[0] > 0
    dv = v.eval(w, 1)
    assert abs(dv) < 4 * abs(du)
    if name == "2":
        assert dv < 0
    # Form the whole height difference before differentiating. Use the
    # implicit chain rule in u, with the same panel parameter throughout.
    gap = h - base_height
    p = gap.eval(w, 1) / du
    q = (gap.eval(w, 2) - p * u.eval(w, 2)) / du**2
    assert abs(p) < R("5e-15") and abs(q) < R("1.4e-12"), (name, p, q)
    a, b = peaks.get(name, (0, 0))
    peaks[name] = max(a, ceil_ball(abs(p), 80)), max(b, ceil_ball(abs(q), 80))


def boundary_jets(k, a, b, peaks):
    # Read all five derivatives, including those used in defining the
    # partial chart corrections. The one-sided charts may overlap.
    width = ar(b - a)
    jets, heights = {}, {}
    original = g.base

    def record(name, *args, **kwargs):
        h = original(name, *args, **kwargs)
        assert len(h) == 6
        heights[name] = h[0]
        jets[name] = tuple(h[1:])
        return h

    g.base = record
    try:
        for G, graphs, _, Q, tube, _, reg, feet in g.candidates(
            k, ar((a + b) / 2), width, 32
        ):
            assert set(jets) == set(graphs)
            for name, (j1, j2) in graphs.items():
                assert j1 is jets[name][int(k == "48")]
                assert j2 is jets[name][4 if k == "48" else 2]
                weld_guard(k, name, G, heights[name], peaks)
            yield G, jets.copy(), Q, tube
    finally:
        g.base = original


def interval(k, G, jets, h, w):
    # Compute graph curvature via trace minus unit tangent entry.
    # Padded graph derivatives include the full weld.
    names = ["b", "2", "a"] if k == "48" else [k]
    vel = [t.eval(w, 1) / h for t in G]
    speed = g.norm(vel)
    assert speed > 0
    kk = []
    ns = []
    outs = []
    for name in names:
        p, q, x, y, z = [
            j.eval(w) + g.sym(R("5e-15" if t < 2 else "1.4e-12"))
            for t, j in enumerate(jets[name])
        ]
        sign = -1 if name == "a" else 1
        Z2 = 1 + p * p + q * q
        frame = g.frames[name]
        du, dv, dn = g.mv(frame, vel)
        assert (p * du + q * dv).overlaps(dn)
        BTT = (x * du**2 + 2 * y * du * dv + z * dv**2) / speed**2
        trace = ((1 + q * q) * x - 2 * p * q * y + (1 + p * p) * z) / Z2
        kk.append(sign * (trace - BTT) / Z2.sqrt())
        normal = g.mul(sign / Z2.sqrt(), g.mv(g.tr(frame), [-p, -q, R(1)]))
        ns.append(normal)
        # In lifted 3-space the tangent and normal give the two conormals.
        trial = g.cross(normal, g.mul(1 / speed, vel))
        a0, a1, _ = g.mv(frame, trial)
        test = g.side(name) * (a0 * dv - a1 * du)
        assert abs(test) > R(".1")
        outs.append(g.mul(1 if test > 0 else -1, trial))
    if k != "48":
        a0, a1, a2 = ns[0]
        sign = 1 if k == "12" else -1
        assert a0 * sign > R(".49")
        ns.extend([[a0, -a1, -a2], [-R(sign), R(0), R(0)]])
        kk.extend([-kk[0], R(0)])
    cyc = []
    for i, conorm in enumerate(outs):
        dot = g.dot(conorm, g.sub(ns[(i + 1) % 3], ns[i - 1]))
        assert abs(dot) > R("1.65"), (k, dot)
        cyc.append(1 if dot > 0 else -1)
    assert len(set(cyc)) == 1
    q = {
        name: cyc[0] * (kk[(i + 1) % 3] - kk[i - 1]) / R(3).sqrt()
        for i, name in enumerate(names)
    }
    if k != "48":
        q["flat" + k] = -2 * q[k]
    return q, speed


# (reference patch, first cap, last cap) in the orientation of C1.
CORNERS = {
    "a": (0, 0, 1),
    "b": (0, 2, 1),
    "2": (1, 1, 2),
    "12": (0, None, 2),
    "24": (1, 0, 1),
    "flat12": (2, None, 1),
    "flat24": (2, 0, 1),
}


def receive(d, k, side, branches, w, inc, edgepoint, margins):
    # Check radial monotonicity and the projected outer end of each
    # terminal mesh edge, not just the spatial length of a ray.
    origin = g.plane(k, g.tip(k, side))
    for G, jets, _, _ in branches:
        x = g.sub([q.eval(w) for q in G], origin)
        v = [q.eval(w, 1) / inc for q in G]
        speed = g.norm(v)
        assert g.dot(x, v) * (1 - 2 * side) > 0
        for name in list(jets) + (["flat" + k] if k != "48" else []):
            f, c0, c1 = CORNERS[name]
            cap = ar(F(d["caps"][f][(c0, c1)[side]][0]))

            def plane(y, f=f, name=name):
                return g.mv(g.frames[name][:2], y) if f != 2 else y[1:]

            r, vv = plane(x), plane(v)
            assert g.dot(r, vv) * (1 - 2 * side) > 0
            if f != 2:
                assert g.dot(vv, g.unit(g.chord(name))) > R(".97") * speed
            if edgepoint is not None:
                y = plane(g.sub([q.eval(edgepoint) for q in G], origin))
                gap = cap - g.norm(y)
                assert gap > R("4e-8"), (k, side, name, gap)
                key = name + "@" + str(side)
                margins[key] = min(margins.get(key, 1 << 44), floor_ball(gap, 44))


def generate(k, c, d, out):
    old = {tuple(key): list(map(F, r)) for key, r in d["robin"]}
    grid = list(map(F, d["knots"]))
    panels = c["tables"][k]
    pts = [F(r[0]) * F(2) ** r[1] for r in panels]
    assert pts[0] == 0 and pts[-1] == 1
    previous = prev_tube = None
    t0 = monotonic()
    counts = [0, 0, 0, 0]
    near = 0
    margins, peaks = {}, {}
    length = R(0)
    u0, u1, u2 = (q.u for q in g.corners[0])
    assert u0 < u1 < u2
    assert g.corners[1][1].u > R(".08") and g.corners[1][2].v > R(".14")
    for i, (a, b) in enumerate(pairwise(pts)):
        assert a < b
        at_tip = b == 1 or (k != "12" and a == 0)
        assert at_tip == (panels[i][6] == "T")
        if at_tip:
            assert b - a == F(1, 1 << 52)
            e = g.terminal(k, int(b == 1))
            left = right = e["root"]
            assert R(".25") < e["length"] / ar(b - a) < 1
            length += e["length"]
            for record, _ in e["geo"].values():
                assert record["m"] * record["dev"].cos() > R(".97")
            tube = R(0)
            counts[0] += 1
            print(json.dumps([str(a), str(b), {}, 0]), file=out)
        else:
            radius = 1 - b if k == "12" else min(a, 1 - b)
            n = max(ceil(8192 * (b - a)), ceil((b - a) * 128 / radius))
            cuts = sorted(
                {a + (b - a) * j / n for j in range(n + 1)}
                | {s for s in grid if a < s < b}
            )
            branches = list(boundary_jets(k, a, b, peaks))
            counts[1] += 1
            counts[2] += len(branches)
            tube = branches[0][-1]
            assert all(r[-1] == tube for r in branches)
            left, right = [
                reduce(g.hull, ([t.eval(z) for t in Q] for _, _, Q, _ in branches))
                for z in (-R(1) / 2, R(1) / 2)
            ]
            for u, v in pairwise(cuts):
                j = bisect_right(grid, u) - 1
                assert grid[j] <= u < v <= grid[j + 1]
                w = ar((u - a) / (b - a) - F(1, 2)).union(
                    ar((v - a) / (b - a) - F(1, 2))
                )
                q, speed = reduce(
                    g.hull, (interval(k, G, M, ar(b - a), w) for G, M, _, _ in branches)
                )
                assert R(".25") < speed < 1
                length += speed * ar(v - u)
                assert (sum(q.values()) + (q[k] if k != "48" else 0)).contains(0)
                if j == 19 or (j == 0 and k != "12"):
                    side = int(j == 19)
                    end = (side and u == grid[-2]) or (not side and v == grid[1])
                    point = (
                        ar(((u if side else v) - a) / (b - a) - F(1, 2))
                        if end
                        else None
                    )
                    receive(d, k, side, branches, w, ar(b - a), point, margins)
                else:
                    for name, z in q.items():
                        lo, hi, A, B = map(ar, old[name, j])
                        assert z.overlaps(lo.union(hi)) and speed.overlaps(
                            A.union(B)
                        ), (k, j, name, z)
                enclosure = {
                    s: [floor_ball(z * speed, 40), ceil_ball(z * speed, 40)]
                    for s, z in q.items()
                }
                print(
                    json.dumps([str(u), str(v), enclosure, ceil_ball(speed, 40)]),
                    file=out,
                )
                counts[3] += 1
        if previous is not None:
            assert len(previous) == len(left) > 0
            dx = max(g.mag(x - y) for x, y in zip(previous, left))
            gap = dx / (tube if tube != 0 else prev_tube)
            assert gap < R(1) / 5
            near = max(near, ceil_ball(gap, 40))
        previous, prev_tube = right, tube
        if i % 250 == 0 or b == 1:
            out.flush()
            print(k, i, counts, near, "time %.1f" % (monotonic() - t0), flush=True)

    assert len(margins) == {"48": 6, "24": 4, "12": 2}[k]
    print(k, "cap gaps, units 2^-44", margins, flush=True)
    if k == "48":
        assert set(peaks) == {"a", "b", "2"}
        print(k, "weld 1st/2nd partial upper, units 2^-80", peaks, flush=True)
    full = length * (2 if k == "12" else 1)
    left, right = map(R, c["branches"][k]["length"])
    assert full.overlaps(left.union(right))
    a, b = map(R, LENGTHS[k])
    assert a < full < b, (k, full)
    print(k, "full length, units 2^-40", floor_ball(full, 40), ceil_ball(full, 40))


def main():
    root, certificate, folder = map(Path, sys.argv[1:4])
    folder.mkdir(exist_ok=True)
    d = json.loads(read_pin(certificate, B_HASH))
    c = init(root, d)
    for k in sys.argv[4:] or ("48", "24", "12"):
        assert k in ("48", "24", "12")
        target = folder / (k + ".jsonl")
        with target.with_suffix(".part").open("w") as out:
            generate(k, c, d, out)
        target.with_suffix(".part").replace(target)
        print(k, sha256(target.read_bytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    main()
