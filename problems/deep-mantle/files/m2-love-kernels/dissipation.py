"""Unused horizontal data and a constant-Q extrapolation stress test.

The latter is numerical and deliberately changes the model. See kernels.md.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
from contextlib import redirect_stdout
from io import StringIO

import numpy as np
from difference import EXAMPLES, earth, perturbed
from flint import arb
from kernel import Transfer
from twins import CASES, certify


def horizontal(tm):
    for top, (edges, q, trial) in CASES.items():
        with redirect_stdout(StringIO()):
            x = certify(tm, top)
        changes = (
            [arb(q)] + [q * t for t in x.entries()] + ([-arb(q * trial)] if len(edges) == 7 else [])
        )
        assert all(
            abs(x * 100 - arb(str(y))) < arb("1e-14")
            for x, y in zip(changes, EXAMPLES[top], strict=True)
        )
        l1, l2 = [
            tm.solve(edges, [1 + sign * z for z in changes], need=False)[0][5] for sign in (1, -1)
        ]
        assert abs(l1 - l2) > 0
        print("elastic", top, "l(+)-l(-)", (l1 - l2).str(18), flush=True)


def run(step):
    def forward(edges, q):
        model = perturbed(edges, q)
        sol = earth.Earth(
            step,
            model=lambda r: earth.dissipative(r, model),
            extra=[6291, *[earth.C + v for v in edges]],
        )
        return np.array([sol.mass * sol.love[0], sol.love[2], sol.mass * sol.love[1]])

    H = [100, 200, 391, 667]
    rows = []
    print("Q model", step, "h,k,l", forward([0, 667], [0]))
    for channel in ("radial", "potential"):
        e = earth.Earth(step, model=earth.dissipative, extra=[6291], channel=channel)
        local = e.kernels(2, 0).sum(axis=0)
        v = []
        for h in H:
            ii = (e.H > 0) & (e.H < h)
            delta = local[ii].sum() + earth.gravity_term(e, 2, 0, ii).sum()
            if channel == "radial":
                delta = e.mass * delta + 3 * e.love[0] * (e.w * e.r**2 * e.rho)[ii].sum()
            v.append(delta)
        rows.append(v)
        print(channel, "integrals", np.array(v))
        print(
            channel,
            "real weights",
            np.real(v[:2]) / v[2].real,
            "complex weights",
            np.array(v[:2]) / v[2],
        )
    table = np.array(rows)
    for d in [0.003, 0.001]:
        fd = np.stack(
            [((forward([0, h], [d]) - forward([0, h], [-d])) / (2 * d))[:2] for h in H], axis=1
        )
        print("FD", d, "max modulus difference", np.max(abs(fd - table)))
        assert np.max(abs(fd - table)) < 5e-7
    twins = []
    for k, row in EXAMPLES.items():
        edges = CASES[k][0]
        q = np.array(row) / 100
        delta = forward(edges, q) - forward(edges, -q)
        print(k, "Q difference h,k,l", delta)
        twins.append(delta)
    return table, np.array(twins)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--second", action="store_true")
    args = p.parse_args()
    np.set_printoptions(precision=10, linewidth=128)
    t1, d1 = run(16)
    t2, d2 = run(8)
    t3, d3 = run(4)
    for t, d in [(t1, d1), (t2, d2)]:
        print("diff vs 4 km", np.max(abs(t - t3)), np.max(abs(d - d3)))
        assert np.max(abs(t - t3)) < 5e-8 and np.max(abs(d - d3)) < 5e-8
    horizontal(Transfer(384, 97, 33) if args.second else Transfer())
