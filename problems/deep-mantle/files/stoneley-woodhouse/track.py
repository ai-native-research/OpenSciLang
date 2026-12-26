"""Post-seal branch-tracking control for the 2S25 s=0 Cowling counterexample.
Uses this study's own strong equations, not the earlier FE code.
CC BY 4.0, dainuofei.
"""

import argparse
import ast
import hashlib
from collections import defaultdict
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import numpy as np
import waves
from compare import EP, cowling
from diagnose import parameters, polynomial_earth
from experiment import MAIN, write
from waves import P4, RADIUS, Boundary, Earth, card, isotropic, operator, voigt
from woodhouse import kernels

# Ephemeral6 used element midpoints for the nominal 3080-3880 km window.
# Eight of the 54 elements from 1221.5 to 3380 km enter it. The first
# point above 3871 km is already too high.
BOTTOM = 3380 - 8 * (3380 - 1221.5) / 54
TOP = 3871
EP_HASH = "e97f99180386b4173f024707cb6224c6c6d6c65f0ed491ce692f8351bdeb7e58"


def cowling_operator(j, w2, x, rho, g, moduli, liquid):
    """Set P=P'=0 in the mechanical rows, hence physical q=4 rho U.

    Keep two decoupled Laplace rows, with the regular and exterior conditions
    of Boundary, solely to preserve its dimensions. They have the zero solution.
    """
    a = operator(j, w2, x, rho, g, moduli, liquid)
    a[..., 0] += a[..., 3] * (P4 * rho)[..., None]
    a[..., 2:4] = 0
    a[..., 2:4, :] = 0
    a[..., 2, 3] = 1
    a[..., 3, 2] = j / x**2
    a[..., 3, 3] = -2 / x
    return a


def setup(deck, problem):
    table = parameters(problem)
    path = problem / "files" / EP / "fe.py"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == EP_HASH
    (reg,) = [
        ast.literal_eval(n.value)
        for n in ast.parse(path.read_text("utf8")).body
        if isinstance(n, ast.Assign)
        and isinstance(n.targets[0], ast.Name)
        and n.targets[0].id == "REG"
    ]
    # Same isotropic polynomials as KW, except the ocean is replaced by crust.
    table[-1] = (*table[-1][:2], *table[-2][2:])
    for row, (a, b, rho, vp, vs, qm, qk) in zip(reg, table[:-1], strict=True):
        assert b == row[0] or (b == 6368 and row[0] == 6371)
        for poly, coeff in zip((rho, vp, vs), row[1:4]):
            np.testing.assert_array_equal(poly.coef, coeff)
        assert (qm or 1e12) == row[-1]
    # Extra knots only split panels. polynomial_earth overwrites the samples.
    for r in [BOTTOM, 3380.0, 3530.0, 3880.0]:
        i = np.searchsorted(deck[0], r * 1000.0)
        if deck[0, i] != r * 1000.0:
            insert = deck[:, i - 1].copy()
            insert[0] = r * 1000.0
            deck = np.insert(deck, i, insert, axis=1)
    e = polynomial_earth(deck, table, replace(MAIN, ocean=False))
    return e.grid


class Model(Earth):
    def __init__(self, grid, scale=1.0, held=None):
        super().__init__(grid, scale)
        self.held = held
        self.bulk, self.mu = voigt(self.c0)
        self.ratio = np.divide(
            self.slope[3], 2 * self.mu, out=np.zeros_like(self.mu), where=self.mu > 0
        )
        self.mu[grid.liquid] = 0.0

    def moduli(self, nu):
        frequency = nu if self.held is None else self.held
        fac = 1 + self.ratio * np.log(frequency * 1e-6)
        return isotropic(self.bulk, self.mu * fac**2)

    def slope_at(self, nu):
        # d/d ln nu at fixed reference velocities, with bulk dispersion off.
        dm = 2 * self.mu * self.ratio * (1 + self.ratio * np.log(nu * 1e-6))
        self.slope = isotropic(np.zeros_like(dm), dm)


def energy(m, lo=BOTTOM, hi=TOP):
    g = m.grid
    select = (g.z > lo / RADIUS) & (g.z < hi / RADIUS)
    return np.sum((g.dm * m.earth.rho * (m.U**2 + m.j * m.V**2))[select]) / m.inertia


def pair(model):
    op = Boundary(model, 25)
    ans = [op.solution(op.root(a, b)) for a, b in [(5390, 5402), (5407, 5420)]]
    assert all(np.max(np.abs(m.P)) + np.max(np.abs(m.Px)) < 1e-11 for m in ans)
    return ans


def model_test(grid, problem, tables):
    for label, optype in [("full", operator), ("Cowling", cowling_operator)]:
        with patch.object(waves, "operator", optype):
            for name, (freq, old100, old391) in cowling(problem).items():
                model = Model(grid)
                op = Boundary(model, int(name.split("S")[1]))
                m = op.solution(op.root(freq - 6, freq + 6))
                model.slope_at(m.nu)
                k = kernels(m, 0)[0]["full"]
                b, d = [RADIUS * np.sum(k * grid.mask(h) * grid.dw) for h in (100, 391)]
                tables["cowling"].append(
                    {
                        "mode": name,
                        "model": label,
                        "nu": m.nu,
                        "nu_EP": freq,
                        "energy": energy(m),
                        "B100": b,
                        "B391": d,
                        "w100": b / d,
                        "w100_EP": old100 / old391 if name != "2S25" else "",
                    }
                )


def compare_branches(grid, tables):
    h = grid.hkm
    masks = {
        "0_100": grid.mask(100),
        "100_391": grid.mask(391) & ~grid.mask(100),
        "core_100": (h < 0) & (h > -100),
    }
    original = pair(Model(grid))
    base = original[0]
    base.earth.slope_at(base.nu)
    k = kernels(base, 0)[0]["full"]
    for case, mask in masks.items():
        value = RADIUS * np.sum(grid.dw * mask * k)
        for eps in [1e-3, 1e-4, 1e-5]:
            record = []
            for sign in (1, -1):
                scale = 1 + sign * eps * mask
                lo, hi = pair(Model(grid, scale))
                chosen = max([lo, hi], key=base.overlap)
                ranked = max([lo, hi], key=energy)
                tables["pairs"].append(
                    {
                        "region": case,
                        "drho": sign * eps,
                        "lo": lo.nu,
                        "hi": hi.nu,
                        "E_lo": energy(lo),
                        "E_hi": energy(hi),
                        "O_lo": base.overlap(lo),
                        "O_hi": base.overlap(hi),
                        "E400_lo": energy(lo, 3080, 3880),
                        "E400_hi": energy(hi, 3080, 3880),
                    }
                )
                # Imitate only the old 2-step choice, to isolate it from convergence.
                held = base.nu
                for _ in range(2):
                    held = max(pair(Model(grid, scale, held=held)), key=energy).nu
                record.append(np.array([chosen.nu, ranked.nu, held]))
            tracked, by_energy, iter2 = (record[0] - record[1]) / (2 * eps)
            tables["selection"].append(
                {
                    "region": case,
                    "eps": eps,
                    "K0": value,
                    "overlap": tracked,
                    "by_energy": by_energy,
                    "by_energy_two_steps": iter2,
                    "rel": tracked / value - 1,
                }
            )
            if eps == 1e-5:
                assert abs(tracked / value - 1) < 1e-5
    print("Cowling candidates", [(m.nu, energy(m), energy(m, 3080, 3880)) for m in original])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("problem", "data", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    args = parser.parse_args()
    grid = setup(card(args.data / "prem_ocean.txt"), args.problem)
    tables = defaultdict(list)
    model_test(grid, args.problem, tables)
    with patch.object(waves, "operator", cowling_operator):
        compare_branches(grid, tables)
    write(args.out, tables)


if __name__ == "__main__":
    main()
