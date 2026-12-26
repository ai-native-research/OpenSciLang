"""Check conditional X-point spectral separation. Run from repository root.

Usage: python -B problems/kelvin-foam/files/kelvin-x-split/check_x.py INPUT
See README.md for the four read-only data files. No downloads, no file writes.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import json
import sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import flint
import lower
import numpy
import scipy
import traces
from estimates import Estimates, mesh
from fields import Field
from model import HERE, SIGNS, Input, v


def verify_table(i, table):
    """Outward endpoints in proof §§3.2–3.5, compared before decimal display."""
    lo, hi, z_lo, z_hi, radius, mass, energy, separate, curvature, robin = table
    if i == 0:
        assert F(".998250") < lo <= hi < F("1.001675")
        assert F("-.004150") < z_lo <= z_hi < F(".004109")
        assert radius < F(".000163") and mass > F(".998248")
        assert energy < F("1.31944") and separate < F("1.36754")
        assert curvature > F(".036107") and robin < F("-.186271")
    else:
        assert F(".997604") < lo <= hi < F("1.002356")
        assert z_lo == z_hi == radius == 0
        assert mass > F(".997602")
        assert energy < F("1.21901") and separate < F("1.25373")
        assert curvature > F(".051425") and robin < F(".144346")


def main(root, path):
    print(
        "Python",
        sys.version.split()[0],
        "NumPy",
        numpy.__version__,
        "SciPy",
        scipy.__version__,
        "python-flint",
        flint.__version__,
    )
    data = path.read_bytes()
    digest = sha256(data).hexdigest()
    print("Field SHA-256", digest)
    published = digest == "77a0d39dac7bacc75f266d97e55eae8ffe05f1985d56d50948393d082ae590f1"
    assert published or path.resolve() != HERE / "fields.json"
    fields = json.loads(data)
    src = Input(root)
    src.verify(root)
    traces.main(src)
    grid = mesh(src)
    parts = lower.stencils(src, grid)
    for sig, lo, hi in zip(SIGNS, ["1", "1.21"], ["1.10", "1.316"]):
        field = Field(src, sig, fields[v.label(sig)])
        estimates = Estimates(src, grid, field)
        bound = lower.certify(src, parts, field, estimates)
        assert F(lo) < bound < estimates.upper < F(hi)
        if published:
            verify_table(SIGNS.index(sig), estimates.table)
            tighter = (("1.003605", "1.098988"), ("1.210480", "1.315077"))
            a, b = map(F, tighter[SIGNS.index(sig)])
            assert F(lo) < a < bound < estimates.upper < b < F(hi)
        print("PASS", v.label(sig), lo, "< first eigenvalue <", hi, flush=True)
    # Squared overlaps follow by projection in a single reflection space.
    assert (F("3.62") - F("1.10")) / (F("3.62") - 1) > F(".9618")
    assert (F("3.62") - F("1.316")) / (F("3.62") - F("1.21")) > F(".9560")
    # M, R and Gamma are external conclusions of #393, not reverified here.
    assert F("1.316") < min(map(F, ("1.734", "2.55", "3.10")))
    assert F("1.21") / F("1.10") == F("1.10")
    if published:
        assert F("1.210480") / F("1.098988") > F("1.1014")
        assert (F("3.62") - F("1.098988")) / (F("3.62") - F("1.003605")) > F(".9635")
        assert (F("3.62") - F("1.315077")) / (F("3.62") - F("1.210480")) > F(".9565")
    print("PASS: two disjoint doublets, conditional on the cited inputs.")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv) == 3 else HERE / "fields.json")
