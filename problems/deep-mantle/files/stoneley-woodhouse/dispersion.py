"""Frequency residuals: dispersion convention, reference deck and comparison set.
Post-comparison sensitivity study. No change to the sealed outputs. CC BY 4.0.
"""

import argparse
import csv
from pathlib import Path

import numpy as np
from experiment import KDR, MAIN, catalogue, ratios, write
from waves import RADIUS, Boundary, Earth, Grid, card, earthscope
from woodhouse import elastic, factors, kernels

# Other entries in the PREM column of KDR13 Table 2, not the observations.
NEAR = {"1S15": 3170.56, "1S16": 3338.61, "2S14": 3063.60, "3S25": 5425.59}
REF = {**KDR, **NEAR, "2S17": 3657.406}  # last value from stoneley-depth
HERE = Path(__file__).parent


def isotropic_pieces(grid):
    """Decide using every tabulated point on a smooth piece, not interpolants."""
    signs = [np.array_equal(a[2:4], a[6:8]) and np.all(a[8] == 1.0) for a in grid.pieces]
    assert signs[0]  # inner core
    return np.array(signs)[grid.owner]


def polynomial(m, derivative, variant, iso):
    """Coefficients of 1, log f, (log f)^2. Inputs are elastic moduli and dM/dlog f."""
    s = derivative.copy()
    q = np.zeros_like(m)
    if variant == "linear":
        return m, s, q
    # For M=A,C,L,N, PREM (3) squared gives M + s log f + s²/(4M) log² f.
    # In liquids L=N=s_L=s_N=0.
    np.divide(s * s, 4 * m, out=q, where=m != 0)
    if variant in ("iso", "shared"):
        q[2] = q[0] - 2 * q[3]
        q *= iso
    elif variant == "eta":
        # Stress test: Voigt P and S factors in both directions, eta fixed.
        eta = m[2] / (m[0] - 2 * m[3])
        s[2] = eta * (s[0] - 2 * s[3])
        q[2] = eta * (q[0] - 2 * q[3])
    else:
        raise ValueError(variant)
    return m, s, q


class Medium(Earth):
    def __init__(self, grid, variant, factor=1.0):
        super().__init__(grid, factor)
        self.variant = variant
        mask = isotropic_pieces(grid)
        if variant == "shared":
            # Even if a deck uses Vph=Vpv at 400-600 km depth, hold
            # the set of quadratic pieces fixed to the original CIG choice.
            r = grid.z[:, 0] * RADIUS
            mask &= (r < 5771) | (r > 5971)
        self.c0, self.first, self.second = polynomial(self.c0, self.slope, variant, mask[:, None])

    def moduli(self, nu):
        x = np.log(nu * 1e-6)
        return self.c0 + x * (self.first + x * self.second)

    def derivative(self, nu):
        return self.first + 2 * np.log(nu * 1e-6) * self.second


class Dispersive(Boundary):
    def __init__(self, earth, ell):
        super().__init__(earth, ell)
        self.coefs = polynomial(
            self.center[1:6].copy(), self.center[7:].copy(), earth.variant, True
        )

    def matrix(self, nu, mode=False):
        # Boundary.matrix will still add x times self.center[7:].
        c, s, q = self.coefs
        x = np.log(nu * 1e-6)
        self.center[1:6] = c + x * x * q
        self.center[7:] = s
        return super().matrix(nu, mode)

    def solve(self, ref):
        nu = self.root(ref - 1, ref + 1)
        self.earth.slope = self.earth.derivative(nu)
        return self.solution(nu)


def radial(mode, ref, eps=2.5e-5):
    grid = mode.grid
    pair = []
    for sign in (-1, 1):
        pert = Medium(grid, mode.earth.variant, 1 + sign * eps * grid.mask(391))
        other = Dispersive(pert, mode.ell).solve(ref)
        assert mode.overlap(other) > 0.99999
        pair.append(other.nu)
    fd = (pair[1] - pair[0]) / (2 * eps)
    k0 = kernels(mode, 0)[0]["full"]
    val = np.sum(grid.dw * RADIUS * grid.mask(391) * k0)
    assert abs(val - fd) < max(1e-5, 1e-5 * abs(val))
    return val, fd


def solve(grid, variant, name):
    ell = int(name.split("S")[1])
    return Dispersive(Medium(grid, variant), ell).solve(REF[name])


def records(data):
    cat = catalogue(data / "modes-full.dat")
    with (HERE / "raw/summary.csv").open(encoding="utf8") as f:
        sealed = {r["mode"]: r for r in csv.DictReader(f)}
    cig = card(data / "prem_ocean.txt")
    emc = earthscope(data / "PREM_1s.csv")
    mask = (cig[0] < 6151000) & (cig[2] != cig[6])
    assert mask.sum() == 7
    low = (emc[0] > 5771000) & (emc[0] < 5971000)
    assert low.sum() == 19
    np.testing.assert_array_equal(emc[2, low], emc[6, low])
    np.testing.assert_allclose(cig[2, mask] - cig[6, mask], 0.4, rtol=0, atol=2e-11)
    assert cig.shape[1] == 183 and emc.shape[1] == 199
    assert list(np.flatnonzero(mask) + 4) == list(range(136, 143))
    vp = 39702.7 - 32616.6 * cig[0, mask] / (RADIUS * 1000)
    assert abs(cig[2, mask] - vp).max() < 0.0054
    assert np.all((vp - cig[6, mask] > 0.395) & (vp - cig[6, mask] < 0.406))
    # One-variable control, distinct from a full card replacement.
    matched = cig.copy()
    matched[6, mask] = matched[2, mask]
    out = []
    for source, deck in (("CIG", cig), ("CIG7", matched), ("EMC", emc)):
        grid = Grid(deck, MAIN)
        for name, ref in REF.items():
            base = solve(grid, "linear", name)
            for variant in (
                ("linear", "iso", "eta") if source == "CIG" else ("linear", "iso", "shared")
            ):
                m = base if variant == "linear" else solve(grid, variant, name)
                overlap = base.overlap(m)
                assert overlap > 0.999
                assert m.checks()["jumpmax"] < 1e-7
                w100, w200 = ratios(grid, kernels(m, 2)[0]["full"])
                if name in sealed and variant == "linear" and source == "CIG":
                    for k, v in (("nu", m.nu), ("w100", w100), ("w200", w200)):
                        np.testing.assert_allclose(v, float(sealed[name][k]), rtol=1e-10)
                # Variation of the *local* elastic law at the old frequency,
                # applied to the unmodified eigenfunction, with dispersive denominator.
                dc = m.earth.moduli(base.nu) - base.c
                estimate = factors(base)[0] * np.sum(grid.dm * elastic(base, 0, dc))
                val, fd = radial(m, ref)
                out.append(
                    {
                        "mode": name,
                        "sample": "eight" if name in KDR else "extra" if name in NEAR else "SD",
                        "card": source,
                        "law": variant,
                        "nu": m.nu,
                        "ref": ref,
                        "residual": m.nu - ref,
                        "catalog": cat[name],
                        "catalog_residual": m.nu - cat[name],
                        "shift": m.nu - base.nu,
                        "prediction": estimate,
                        "overlap": overlap,
                        "w100": w100,
                        "w200": w200,
                        "radial391": val,
                        "fd391": fd,
                    }
                )
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    data = records(args.data)
    for variant in ("linear", "iso", "eta"):
        a = [r for r in data if r["card"] == "CIG" and r["law"] == variant]
        for group in ("eight", "extra", "SD"):
            x = [r["residual"] for r in a if r["sample"] == group]
            print(
                f"{variant:6} {group:6} n={len(x)} RMS={np.linalg.norm(x) / np.sqrt(len(x)):.8f}",
                f"range=[{min(x):.8f},{max(x):.8f}] microHz",
            )
    write(args.out, {"residuals": data})
