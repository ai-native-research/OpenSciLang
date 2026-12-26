"""Optional comparisons with published open-boundary files (data only).
No reference file enters the eigensolver or the certificates.
dainuofei, CC BY 4.0.
"""

import csv
import json
from fractions import Fraction as F
from pathlib import Path

from levels import GS
from sectors import PAIRS
from tables import labels
from witness import up


def compare(spectra, obs):
    files = Path(__file__).resolve().parent.parent
    path = files / "qsl-ed-2x2-4x4-open" / "corr_4x4.csv"
    other = files / "qsl-open-audit" / "independent.json"
    with path.open(encoding="utf-8") as fp:
        old = {}
        for row in csv.DictReader(fp):
            key = F(row["g"]), (int(row["i"]), int(row["j"]))
            assert key not in old
            old[key] = F(row["SiSj"])
    assert set(old) == {(g, b) for g in GS for b in PAIRS}
    diff = [abs(v - obs[False, g].C[b]) + obs[False, g].base.eta for (g, b), v in old.items()]
    print("GavinNull C", len(diff), "max error <=", up(max(diff), 17))
    assert max(diff) <= F(5, 10**13)
    with other.open(encoding="utf-8") as fp:
        reference = json.load(fp, parse_float=F)["square"]
    assert {F(key) for key in reference} == set(GS)
    de, dc, dd = [], [], []
    for key, ref in reference.items():
        g = F(key)
        x = obs[False, g]
        assert len(ref["levels"]) >= 12
        for group, row in zip(spectra[False, g], ref["levels"]):
            (a,) = group
            assert (a.spin, a.mult, labels(a, False)[1]) == (row["S"], row["d"], row["ir"])
            de.append(abs(a.rho - row["E"]) + a.err)
        assert [(i, j) for i, j, *_ in ref["pairs"]] == PAIRS
        assert len(ref["D_upper"]) == 120
        for i, b in enumerate(PAIRS):
            dc.append(abs(x.C[b] - ref["pairs"][i][2]) + x.base.eta)
            assert len(ref["D_upper"][i]) == 120 - i
            for j, e in enumerate(PAIRS[i:]):
                dd.append(abs(x.D[b, e] - ref["D_upper"][i][j]) + F(3, 2) * x.base.eta)
    for kind, vals in [("E", de), ("C", dc), ("D", dd)]:
        print("qsl-open-audit", kind, len(vals), "max error <=", up(max(vals), 18))
        assert max(vals) < F(5, 10**14)
