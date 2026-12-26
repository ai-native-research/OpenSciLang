"""Conditional spectral verification. Run from the OpenSciLang repository root.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
Python 3.12, python-flint, NumPy, SciPy, mpmath.
Pass the path prepared by fetch.py. No external Project Kelvin Python is
executed in this stage. The exact hypotheses are stated in the record.
"""

import argparse
import json
from hashlib import sha256
from pathlib import Path

from arcs import read_pin
from bounds import (
    A2,
    AE,
    ALL_PLUS,
    AO,
    B2,
    BE,
    BO,
    CUBES,
    EXTRA,
    MASS,
    OUTER,
    PRICE,
    RADIUS,
    STRONG,
    SWAP_PLUS,
    TARGET,
    F,
    acoustic,
    axial,
    exterior,
    gamma,
    gamma_mass,
    periods,
    refined,
)
from fetch import CERT
from geometry import collect, encode, endpoint, input_bounds, pack_verify, pins
from lattice import Mesh
from patch import BY_TYPE, UNIFORM, check_bridge, compress, local, v
from waves import Symbol

HERE = Path(__file__).resolve().parent
MOMENTS = "795965bf7bdccf99efe8598089eb106f765c771a86bf478e2418afd9787baf2f"


COARSE_HASH = "410e4cbc62fc9c2bb251c65311ec63446cf9d0d77e06a277897c4d6f5e012835"


def prepare(root, coarse=None, *, by_type=False):
    d = v.load_data(root / CERT)
    check_bridge(d)
    caps = v.cap_check(d)
    ref = v.local_data(d, caps, False)
    topo = v.topology(d)
    v.audit_complex(d, topo)
    mesh = Mesh(d)
    rows = json.loads(read_pin(HERE / "moments.json", MOMENTS))
    curve = pins(d, root)[0]
    pack_verify(rows, collect(HERE, d, curve))
    print(
        "PASS: bundled arc segments imply the integral table for the assumed tail bound"
    )
    if coarse is not None:
        old = collect(coarse, d, curve, coarse=True)
        assert sha256(encode(old)).hexdigest() == COARSE_HASH
        changed = [(a[0], a[1]) for a, b in zip(rows, old, strict=True) if a != b]
        assert len(changed) == 12 and all(endpoint(n, j) for n, j in changed)
        print("Coarser .02 terminal control, changed rows", changed)
        rows = old
    budget = input_bounds(d, root, rows, by_type=by_type)
    return (d, ref, caps, rows, budget), mesh


def main(root, coarse=None, *, by_type=False):
    density = BY_TYPE if by_type else UNIFORM
    print("Welded reference Hessian inputs", density)
    args, mesh = prepare(root, coarse, by_type=by_type)

    def origin(a):
        data = local(*args, a, F(".46"), F(".025"), F(".12"), density=density)
        # Outward endpoints used by the separate standard-library scalar check.
        assert (
            data[-1]
            < {
                AE: F(".000644"),
                AO: F(".000548"),
                STRONG: F(".001788"),
                A2: F(".000760"),
            }[a]
        )
        return data

    for sign, a, b, lam in [(1, AE, BE, F("1.25")), (-1, AO, BO, F("1.16"))]:
        data = origin(a)
        S = compress(data, lam, None)
        ph = F(".36")
        mesh.gamma(S, sign, ph, 0 if sign > 0 else 3)
        gamma(mesh, data, lam, ph, b, kernel=True)
    data = origin(STRONG)
    for sector, lam, ph, b, sigma in [
        (None, F(".71"), F(".30"), MASS, F(".6")),
        ("xyz+", F("1.25"), F(".36"), ALL_PLUS, F(".7")),
        ("xy", F(".78"), None, SWAP_PLUS, None),
    ]:
        S = compress(data, lam, None)
        mesh.gamma(S, 1, ph, 0, sector)
        gamma(mesh, data, lam, ph, b, sigma=sigma)
    data = origin(A2)
    ph, lam = F(".22"), F(".735")
    S = compress(data, lam, None)
    mesh.gamma(S, -1, ph, 3)
    gamma(mesh, data, lam, ph, B2, PRICE, F(".6"))
    acoustic()
    refined()
    axial()
    data = local(*args, density=density)
    lam, ph = F("3.12"), F(1)
    S = compress(data, lam, None)
    mesh.gamma(S, 1, ph, 0)
    mesh.gamma(S, -1, ph, 3)
    gamma_mass(mesh, data, lam, ph, F(".5"))
    # Increasing radii. Each proof covers everything beyond that radius,
    # the matching inequality is only needed up to the next radius.
    bands = [
        (".27", ".043", ".075", OUTER),
        (".30", ".059", ".075", ".050"),
        (".36", ".092", ".070", ".083"),
        (".47", ".168", ".067", ".159"),
        (".65", ".340", ".060", ".331"),
        (".93", ".680", ".050", ".671"),
        ("1.31", "1.15", ".040", "1.14"),
    ]
    assert F(bands[0][0]) == RADIUS
    totals = []
    for i, (s, lam, slope, goal) in enumerate(bands):
        radius = F(s)
        upto = F(bands[i + 1][0]) ** 2 if i + 1 < len(bands) else F(3)
        assert upto > radius**2
        P = 6
        S = compress(data, F(lam), P)
        mu = exterior(mesh, data, F(lam), P)
        assert mu > F(goal) > TARGET * upto
        H, den = mesh.polynomial(S)
        symbol = Symbol(H, den, mesh.pos)
        if not i:
            mesh.controls(S, H, den)
            symbol.negative()
        totals.append(symbol.cover(radius**2, F(slope)))
    print(
        "Group sums: boxes, tried, passed, used, phases, covered",
        *[sum(row[j] for row in totals) for j in (0, 1, 2, 3, 4, 6)],
    )
    for wave, lam, goal in [(F(1), "0.87", "0.85"), (F(2, 3), "0.41", "0.39")]:
        for n in (1, 2, 3):
            phase = (wave,) * n + (F(0),) * (3 - n)
            P = 12
            val = F(lam) * n
            S = compress(data, val, P)
            mu = exterior(mesh, data, val, P)
            assert mu > F(goal) * n
            H, den = mesh.polynomial(S)
            Symbol(H, den, mesh.pos).point(phase)

    def isolated(m, lam, goal, p, tests):
        print("Cubic period", m, "lambda", lam, "goal", goal, "P", p)
        S = compress(data, F(lam), F(p))
        assert exterior(mesh, data, F(lam), F(p)) > F(goal)
        H, den = mesh.polynomial(S)
        symbol = Symbol(H, den, mesh.pos)
        for r, lift in tests:
            phase = (F(2, m),) * r + (F(0),) * (3 - r)
            symbol.point(phase, lift)

    isolated(2, "1.75", "1.734", 12, [(2, 0)])
    isolated(2, "2.35", "2.33", 12, [(1, 4)])
    for m, lam, goal, _, p in CUBES:
        tests = [(2, 0), (3, 0)]
        if m <= 6:
            tests.append((1, 2))
        isolated(m, lam, goal, p, tests)
    for m, r, lam, goal, p in EXTRA:
        isolated(m, lam, goal, p, [(r, 0)])
    periods(bands)
    # Deliberately over-tighten the X threshold in this reduced test.
    tight = compress(data, F(1), 12)
    H, den = mesh.polynomial(tight)
    Symbol(H, den, mesh.pos).negative((1, 0, 0))
    print("PASS: conditional bound", TARGET, "times squared reduced wave number")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument(
        "--by-type", action="store_true", help="use finer C1.3 Hessian inputs"
    )
    parser.add_argument(
        "--coarse-control",
        type=Path,
        metavar="PIECES",
        help="rebuild and substitute the coarser endpoint moments",
    )
    args = parser.parse_args()
    main(args.root, args.coarse_control, by_type=args.by_type)
