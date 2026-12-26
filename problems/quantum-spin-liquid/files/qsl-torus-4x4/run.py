"""Generate and verify 4x4 torus and open-square benchmarks. CC BY 4.0.
Author: dainuofei. Requires Python 3.10+, NumPy and SciPy. No network access.
"""

import argparse
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import scipy
from band import B, G, M, X, u_of, verify_band
from levels import GS, defect, spectrum
from measure import measure
from sectors import DIM, Square
from tables import curves, grid, observables, save
from witness import rounded


def match_bands(g, groups, est):
    """Cross-check the unshifted and shifted / normalised spectra."""
    u = u_of(g)
    for key in [G, B, M if g <= F(".55") else X]:
        a = est.at(key, u)
        x = next(x for group in groups for x in group if x.key == key)
        assert x.rho - x.err <= (1 + g) * a.high and x.rho + x.err >= (1 + g) * a.low


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path(".cache/qsl-torus-4x4"))
    cli.add_argument(
        "--band-only",
        action="store_true",
        help="Check torus spectrum and all-u theorem; skip open square and observables",
    )
    cli.add_argument(
        "--compare",
        action="store_true",
        help="Also compare with adjacent open-square reference data",
    )
    cli.add_argument(
        "--check", action="store_true", help="Compare new CSVs byte for byte with the included ones"
    )
    args = cli.parse_args()
    folder = args.out.resolve()
    root = Path(__file__).resolve().parent
    if folder == root or root in folder.parents:
        cli.error("Choose an output directory outside the attachment directory.")
    if args.band_only and args.compare:
        cli.error("--compare needs the full calculation")
    folder.mkdir(parents=True, exist_ok=True)
    print("Python", sys.version.split()[0], "NumPy", np.__version__, "SciPy", scipy.__version__)
    spectra, obs, duplicates, sizes = {}, {}, [], []
    for p in [True] if args.band_only else [True, False]:
        s = Square(p)
        print(
            "periodic" if p else "open",
            "edges",
            len(s.nn),
            "+",
            len(s.nnn),
            "M=0 dimension",
            DIM,
            "blocks",
            len(s.blocks),
            "max order",
            max(b.n for b in s.blocks.values()),
        )
        for key, block in s.blocks.items():
            sizes.append(("P" if p else "O", key, block.n, block.copies))
        if p:
            # In particular this proves the B-Y equality required at u=0.
            spectra[p, GS[0]] = spectrum(s, GS[0])
            est = verify_band(s)
            grid(est, folder)
            curves(est, folder)
        for g in GS:
            if (p, g) not in spectra:
                spectra[p, g] = spectrum(s, g)
            groups = spectra[p, g]
            base = groups[0][0]
            print(
                "g",
                rounded(g, 2),
                "E0",
                rounded(base.rho, 16, base.err),
                "spin",
                base.spin,
                "block",
                base.key,
            )
            if p:
                match_bands(g, groups, est)
                duplicates.append((rounded(g, 2), *defect(s, g, groups)))
            if not args.band_only:
                obs[p, g] = measure(s, g, base)
    save(folder, "defects.csv", "g duplicate_E0 change", duplicates)
    names = ["barriers", "grid", "curves", "defects"]
    if not args.band_only:
        save(folder, "blocks.csv", "bc block size copies", sizes)
        observables(spectra, obs, folder)
        names += ["blocks", "levels", "summary", "pairs", "dimers", "structure", "boundary"]
    if args.compare:
        from compare import compare

        compare(spectra, obs)
    if args.check:
        for name in names:
            path = name + ".csv"
            assert (folder / path).read_bytes() == (root / path).read_bytes(), path
        print("identical CSV files", len(names))
    print("PASS")


if __name__ == "__main__":
    main()
