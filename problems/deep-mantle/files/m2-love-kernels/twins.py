"""Distinct radial density profiles with equal M2 h2 and k2, mass and inertia.

For each profile solve the full tide equations again, including the
gravity in and above the perturbed region. See twins.md for the proof.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
from itertools import pairwise

from flint import arb, arb_mat, fmpq
from kernel import Transfer, integrate, ode

CASES = {
    391: ((0, 100, 150, 200, 250, 300, 391), fmpq(3, 4000), fmpq(417, 1000)),
    667: ((0, 100, 138, 196, 370, 578, 667), fmpq(1, 500), fmpq(295, 100)),
    1050: ((0, 100, 370, 701, 955, 1050), fmpq(3, 500), fmpq(1)),
}


def col(values):
    return arb_mat([[t] for t in values])


def problem(tm, case):
    edges, amplitude, trial = CASES[case]

    def field(x, sign):
        # First slab held fixed, next four adjustable, remaining last (if any) fixed.
        a = [arb(1)] + x.entries() + ([-arb(trial)] if len(edges) == 7 else [])
        scale = [1 + sign * amplitude * t for t in a]
        y, panels = tm.solve(edges, scale)
        rows = []
        for i, (low, high) in enumerate(pairwise(edges)):
            if 1 <= i <= 4:
                integral = integrate(panels, low, high)
                rows.append([v / scale[i] for v in integral[:4]])
        return col(y[:4]), arb_mat(rows).transpose()

    def equations(x):
        plus, j = field(x, 1)
        minus, k = field(x, -1)
        return (plus - minus) / amplitude, j + k, plus, minus

    initial = [-8, 8, -2, 1] if case == 391 else [-trial, trial, -trial, trial]
    return equations, col(initial)


def small(tm, case):
    edges, _, trial = CASES[case]
    _, panels = tm.solve(edges, [1] * (len(edges) - 1))
    data = [integrate(panels, a, b)[:4] for a, b in pairwise(edges)]
    a = arb_mat(data[1:5]).transpose()
    rhs = -col(data[0])
    if len(data) == 6:
        rhs += col(data[-1]) * trial
    assert abs(a.det()) > 0
    solution = a.solve(rhs)
    limit = {391: 8, 667: 3, 1050: 1}[case]
    assert all(abs(v) < limit for v in solution.entries())
    print("linear", case, "det", a.det().str(9), "ratios", *[v.str(13) for v in solution.entries()])


def certify(tm, case, steps=4):
    system, x = problem(tm, case)
    for _ in range(steps):
        diff, j, *_ = system(x)
        x = (x - j.solve(diff)).mid()
    value, deriv, _, _ = system(x)
    inverse = deriv.mid().inv().mid()
    r = arb(2) ** -110
    box = col([v + arb(0, r) for v in x.entries()])
    _, wide, p, m = system(box)
    residual = ode.norm(inverse * value)
    contraction = ode.norm(ode.identity(4) - inverse * wide)
    print("depth", case, "residual", residual.str(5), "slope bound", contraction.str(5), flush=True)
    assert residual + contraction * r < r
    assert abs(inverse.det()) > 0
    assert p.overlaps(m)
    _, q, _ = CASES[case]
    for v in box.entries():
        assert abs(q * v) < fmpq(3, 500)
    print("edges", *CASES[case][0])
    print(
        "first density changes, percent",
        *[
            v.str(22)
            for v in [arb(q * 100)]
            + [q * 100 * w for w in box.entries()]
            + ([-arb(CASES[case][2]) * q * 100] if case in (391, 667) else [])
        ],
    )
    for name, a, b in zip(("h", "k", "mass", "moment"), p.entries(), m.entries(), strict=True):
        print("common", name, a.intersection(b).str(18))
    return box


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--second", action="store_true")
    args = p.parse_args()
    obj = Transfer(384, 97, 33) if args.second else Transfer()
    for key in CASES:
        small(obj, key)
        certify(obj, key)
