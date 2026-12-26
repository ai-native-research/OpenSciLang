"""Optional search for inflation witnesses. This suggests endpoints only.
Use thresholds.py for all proofs. See methods.md section 6.
CC BY 4.0 dainuofei with OpenAI Codex (GPT-6).
"""

import argparse
import math
from pathlib import Path

import cases as c
import energy as e
import numpy as np
from scipy.optimize import minimize
from thresholds import BASE, check, primary, read_events


def propose(p, seed, near):
    """Work in units of uninflated errors, with a weight on depth when near=True."""
    l, r = p.l, p.r
    d = float(p.d0)
    scale = float(p.yfac / p.p0) if near else 1.0
    a, b = map(float, (p.a, p.b))
    pos, h = float(p.p0), float(p.px)
    pl, pr = map(float, (p.pl, p.pr))
    fac = float(e.m.D0 * p.sh / (2 * e.m.V0) / (e.A(11) / 10))
    cutoff = float(100 * p.sh)
    slope = float(p.yfac)
    G, sn = np.array([[float(t.g), float(t.fg)] for t in (l, r)]).T
    mat = np.array([[tuple(map(float, i)) for i in (t.g0, t.a, t.b, t.c)] for t in (l, r)])

    def loss(u):
        x, y, *q = u
        y = y / scale
        return (x * x + (y - d) ** 2 + np.dot(q[:4], q[:4])) / (25 - np.dot(q[4:], q[4:]))

    def slack(u):
        x, y, t1, t2, t3, t4, f1, f2 = u
        y = y / scale
        p1, p2 = pos + h * x + pl * y, pos + h * x - pr * y
        z1, z2 = b * x + a * (y - d), a * x - b * (y - d)
        v = (mat[1, 0] + mat[1, 1] * z2 + mat[1, 2] * t3 + mat[1, 3] * t4) / p2 - (
            mat[0, 0] + mat[0, 1] * z1 + mat[0, 2] * t1 + mat[0, 3] * t2
        ) / p1
        w = v[0].real
        q = v[0] - cutoff if w > cutoff else v[0] + cutoff if w < -cutoff else 0.0
        g = (
            G
            + 5 * np.log10(np.array((p1, p2)) / 100)
            - 2.5 * np.log10(1 + np.array((f1, f2)) / sn)
        )
        mass = sum(
            10 ** (3.129 + g * (-1.5406 + g * (0.27513 + g * (-0.021661 + g * 0.0005991))))
        )
        ratio = (1 / p1 + 1 / p2) * np.sqrt(1 + (slope * y * 2 / (p1 + p2)) ** 2)
        return 1.0 - 1e-9 - fac * ratio * (q * q + v[1] ** 2) / mass

    def jac(fn):
        return lambda u: np.array([fn(u + eps).imag / 1e-16 for eps in 1e-16j * np.eye(8)])

    seed = np.array(seed, dtype=float)
    seed[1] = 0 if near else seed[1]
    res = minimize(
        loss,
        seed,
        jac=jac(loss),
        method="SLSQP",
        constraints=[{"type": "ineq", "fun": slack, "jac": jac(slack)}],
        bounds=[(-8, 8), ((d - 8) * scale, (d + 8) * scale)] + [(-8, 8)] * 4 + [(-3, 3)] * 2,
        options={"ftol": 3e-13, "maxiter": 200},
    )
    z = res.x.copy()
    z[1] /= scale
    return math.sqrt(res.fun), z


def run(archive, out):
    e.m.constants(224)
    groups, _ = e.load_inputs(archive)
    results = []
    ledger = c.read(c.HERE / "results.csv")
    points = {
        (w["row1"], w["case"]): [float.fromhex(w[k]) for k in c.POINT]
        for w in c.read(c.HERE / "witnesses.csv")
    }
    for (row, _, data, meta, *_), line in zip(groups, ledger, strict=True):
        check(meta["row1"] == line["row1"], "sample order")
        for v, k in [("e", 0), ("a", 63)]:
            s = line["states"]
            if s[k] == "N" and s[c.NAMES.index(v + "_f160")] != "N":
                p = e.Joint(e.columns(row, data, c.CASES[k]), 8, e.A(1))
                label = next(w for w in c.VARIANCE if s[c.NAMES.index(v + "_" + w)] != "N")
                seed = np.array(points.get((line["row1"], v + "_" + label), [0.0] * 8))
                seed[:6] *= math.sqrt(c.VARIANCE[label][0] / c.VARIANCE[label][1])
                val = []
                for near in (True, False):
                    f, z = propose(p, seed, near)
                    cost, _, factor = p.witness(tuple(e.A(float(u)) for u in z), 50)
                    if cost < 64 and factor < e.A(11) / 10:
                        val.append((f, z))
                check(bool(val), ("no suggestion", p.i))
                f, z = min(val, key=lambda t: t[0])
                lo = int(f * BASE - 0.5)
                hi = lo + 2
                key = "EDR3" if k == 0 else "AGIS"
                # The closest two events have a smaller gap than the normal
                # independent-check allowance. Keep both brackets disjoint.
                coarse = 1490000 if p.i == 937769 else lo - 400
                z[:6] /= hi / BASE
                pt = {k: float(u).hex() for k, u in zip(c.POINT, z, strict=True)}
                results.append(dict(release=key, row1=p.i, coarse=coarse, lo=lo, hi=hi, **pt))
    out.mkdir(exist_ok=False, parents=True)
    c.save(out, "thresholds", sorted(results, key=lambda r: r["lo"]))
    primary(read_events(out), archive, 224)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("output", type=Path)
    opt = cli.parse_args()
    run(opt.archive, opt.output)
