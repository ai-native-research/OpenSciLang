#!/usr/bin/env python3
"""Post-comparison checks. dainuofei, CC BY 4.0. No code is run from the cited files."""
# Original work by dainuofei with OpenAI Codex (GPT-6).
# https://creativecommons.org/licenses/by/4.0/
import argparse
from decimal import Decimal as D, ROUND_DOWN, ROUND_HALF_UP
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import json
import re
import tarfile
from urllib.request import urlopen

import audit as a

LEGACY = "e25573c92545ba30247c96e20d3017f8152966a58e092fb17c6f0d30ddc4cfe9"
TEX = "fb69ed30db723cff542549620f8749ff257bdd2466b16b6c6ea5978d9572f9c6"
SOURCE = "https://arxiv.org/e-print/2512.00116v1"


def get(path, url, digest):
    if path is not None:
        data = path.read_bytes()
    else:
        with urlopen(url, timeout=45) as src:
            data = src.read(2_000_000)
    a.require(sha256(data).hexdigest() == digest, f"check input with expected SHA256 {digest}")
    return data


def excerpt(original, rows):
    # Read only the numeric data literal. No execution or import of the submitted program.
    draft = json.loads(get(original, None, LEGACY))["draft"]
    text = draft["artifact"]
    block = text.split("rows = [", 1)[1].split("]", 1)[0]
    tuples = re.findall(r"\(([.0-9,e+ -]+)\)", block)
    a.require(len(tuples) == 9, "nine rows expected")
    for n, fields in enumerate(tuples, 623):
        a.require(tuple(map(D, fields.split(","))) == rows[n][2:], f"excerpt at {n}")
    print("original.json: 9 x 6 numeric cells (lines 623-631) match")
    print("signed differences 625 minus 630: Teff [K]",
          f"{a.TEN**rows[625].temp-a.TEN**rows[630].temp:.8f}")


def preview(path, rows):
    data = get(path, SOURCE, TEX)
    with tarfile.open(fileobj=BytesIO(data), mode="r:gz") as src:
        lines = src.extractfile("ms_arxiv.tex").read().decode("utf-8").splitlines()
    counts = {ROUND_DOWN: 0, ROUND_HALF_UP: 0}
    for i, line in enumerate(lines[164:169], 23):
        fields = line.replace("$-$", "-").replace("D", "E").replace("\\", "").split("&")
        age, *values = map(D, fields)
        a.require(age == rows[i].age and len(values) == 5, "preview format")
        for mode in counts:
            counts[mode] += sum(v == x.quantize(D("1e-5"), rounding=mode)
                                for v, x in zip(values, rows[i][3:]))
    a.require(counts == {ROUND_DOWN:25, ROUND_HALF_UP:15}, "preview precision")
    print("arXiv v1 Table 1: 5/5 ages match. Of 25 other cells:", counts)


def invariants(groups):
    # Independent SI check. IAU 2015 B3 and CODATA 2018 (displayed digits).
    # Gravity in the table is in cm/s^2. Convert the SI result from m/s^2.
    iau = (100*4*a.PI*D("5.670374419e-8")*D("1.3271244e20")/D("3.828e26")).log10()
    cgs = (4*a.PI*D("5.670374419e-5")*D("1.3271244e26")/D("3.828e33")).log10()
    a.require(abs(iau-cgs) < D("1e-25"), "SI to CGS")
    print(f"K r7385={a.K:.12f} nominal={iau:.12f} nominal-r7385={iau-a.K:.12f}")
    errors = {}
    above = []
    rounded = set()
    print("Track: count beta > 1, maximum beta and line")
    for tr, rows in groups.items():
        for r in rows:
            # Ratio of radii calculated from Stefan-Boltzmann and gravity separately.
            rl = (a.LS*a.TEN**r.lum/(4*a.PI*a.SIG))**a.HALF / a.TEN**(2*r.temp)
            rg = (a.G*a.MS*r.mass/a.TEN**r.grav)**a.HALF
            errors[r.line] = 2*(rl/rg).log10()
            rounded.add((errors[r.line]+a.K).quantize(D("1e-5")))
            a.require(abs(errors[r.line]+6*a.shifted(r, r.mass)[0]) < D("1e-25"), "two forms")
        high = [r.line for r in rows if r.beta > 1]
        above.extend(high)
        print(tr, len(high), *max((r.beta, r.line) for r in rows))
    print("total beta > 1", len(above))
    worst = max(errors, key=lambda n: abs(errors[n]))
    a.require(len(above)==6322 and max((r.beta,r.line) for r in groups[D(20)]) ==
              (D("1.013809"),18760), "high beta counts and peak")
    print("K values at 5 decimals", *(str(k) for k in sorted(rounded)))
    a.require(worst==391 and abs(errors[worst])<D("3e-6"), "radius control")
    print("max |error| [dex], line", f"{abs(errors[worst]):.10e}", worst)
    print("max |error| on nine rows", f"{max(abs(errors[i]) for i in range(623, 632)):.10e}")
    print("signed errors at 625 and 630", *(f"{errors[i]:.10e}" for i in (625, 630)))
    # The identity remains true even if the age or beta is corrupted.
    r = groups[D("1.5")][55]
    s = r._replace(age=r.age-5000, beta=r.beta+D(".1"))
    a.require(a.shifted(s, s.mass) == a.shifted(r, r.mass), "age/beta independence")
    print("age -5000 yr and beta +0.1 leave the invariant unchanged")
    # Positive control: perturb only log g by ten printed units.
    g_changed = r._replace(grav=r.grav+10*a.U)
    a.require(abs(6*a.shifted(g_changed, g_changed.mass)[0]) > D("6e-6"), "bad gravity")
    print("log g +1e-5 violates the 6e-6 bound")


def short_steps(rows):
    # Repeat the 15-solar-mass construction of audit.witness_ties and check
    # its step growth separately from the all-track, no-wind calculation.
    block = [x for x in rows if 16099 <= x.line <= 16126]
    steps = [(x.mass-y.mass)/(D("8.7")*a.shifted(x, x.mass)[1]) for x, y in a.pairs(block)]
    ratios = [v/u for u, v in a.pairs(steps)]
    a.require(len(ratios) == 26 and 0 < min(ratios) <= max(ratios) <= D("1.2"), "15 step ratios")
    print("15 Msun joint example, min/max step ratios", f"{min(ratios):.9f}", f"{max(ratios):.9f}")


def interpolation(rows):
    # Deliberate misuse as a diagnostic; do not rely on a specific out-of-contract result.
    import numpy as np
    print("NumPy", np.__version__, "query row 628: scalar, after 2.34e9, mismatches over input nodes")
    for label, selected in (("input", rows), ("omit 625", [x for x in rows if x.line != 625])):
        xp = np.array([float(x.age) for x in selected])
        fp = np.array([float(x.beta) for x in selected])
        target = float(rows[58].age)
        print(label, f"{np.interp(target, xp, fp):.12f}",
              f"{np.interp([2.34e9, target], xp, fp)[1]:.12f}",
              int(np.count_nonzero(np.abs(np.interp(xp, xp, fp)-fp) > 1e-10)))


def compare(groups, original, tex):
    by_line = {x.line: x for rows in groups.values() for x in rows}
    excerpt(original, by_line)
    preview(tex, by_line)
    invariants(groups)
    short_steps(groups[D("15.0")])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--table", type=Path)
    cli.add_argument("--tex", type=Path, help="arXiv v1 e-print tar.gz")
    cli.add_argument("--original", type=Path,
                     default=Path(__file__).resolve().parents[1]/"legacy-6968db49bd6a"/"original.json")
    cli.add_argument("--numpy", action="store_true", help="also demonstrate invalid node order")
    args = cli.parse_args()
    groups = a.parse(get(args.table, a.URL, a.SHA))
    compare(groups,args.original,args.tex)
    if args.numpy:
        interpolation(groups[D("1.5")])
