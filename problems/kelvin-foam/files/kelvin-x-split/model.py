"""X point comparison. dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.

Read-only inputs. Run from the OpenSciLang root. See proof.md for hypotheses.
The two older OpenSciLang programs are by the same account, under CC BY 4.0.
"""

import json
import sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions are required. Run without -O.")

HERE = Path(__file__).resolve().parent
BAND = HERE.with_name("kelvin-bloch-band")
ODD = HERE.with_name("kelvin-odd-gap")
assert ODD == Path("problems/kelvin-foam/files/kelvin-odd-gap").resolve()
PINS = {
    ODD / "verify.py": "59e9803f46f6f11c5af10d21a8dc7d578ec58383c91ff98c431f6361f1d40c6f",
    BAND / "patch.py": "5e5d6ecf38d318d0d1bf76f414bcb520a7d7aa52cff6a705929cf3d4a9886f65",
    BAND / "geometry.py": "f5f2ba8d415c144f077425bb68f379bd9176c271d89130494a6e2c2d8e827d5f",
    BAND / "arcs.py": "9d9447ced17276f945469cee8e7be6875f62281979f7a5ea1ebfb1778455954e",
    BAND / "tips.py": "cc225063f633f5dc8deca7ceeac37a6d9bcf05caf55dd3e4d85d4fdee9c6c9c2",
    BAND / "fetch.py": "f85295419f1bac81b36a2e5f186b711e6c7cd2a6058cc557845eef457d52957f",
    BAND / "moments.json": "795965bf7bdccf99efe8598089eb106f765c771a86bf478e2418afd9787baf2f",
}
for path, digest in PINS.items():
    assert sha256(path.read_bytes()).hexdigest() == digest, path.name

sys.path.insert(0, str(BAND))
import geometry
import patch
from fetch import CERT
from patch import (
    EG,
    EM,
    JREL,
    sqrt_up,  # noqa: F401 - shared exact square-root routine
    v,
)

for path in PINS:
    if path.suffix == ".py":
        assert Path(sys.modules[path.stem].__file__).resolve() == path

SIGNS = (1, 1, -1), (1, -1, 1)
SCALE = 1 << 26
# Each reference chart is a half, half, or quarter of a whole face, respectively.
AREA = (
    (F(".43801317402927") / 2, F(".43801317403525") / 2),
    (F(".30522875295197") / 2, F(".30522875296525") / 2),
    (F(".1381479051899790"), F(".1381479051899791")),
)
# True integrated squared curvature per chart, rounded down from #393 §4.
MIN_CURV = F(".00909"), F(".01545"), F(0)
assert 2 * MIN_CURV[0] < F("1.195967272") / 24 - F(".031639722")
assert 2 * MIN_CURV[1] < F(".030910714")
DELTA, EPS = F(".4"), F(".007")


def display(*values):
    return " ".join(f"{float(v):.10g}" for v in values)


def node(i, j):
    return i * 21 + j


def boundary(side, k):
    return (node(k, 0), node(0, k), node(20, k), node(k, 20))[side]


def edges(rows):
    """Return endpoint indices in the orientation of the published moments."""
    lookup = {(s, i): m for s, i, m, _ in rows}
    for f, names in enumerate(v.TRACE):
        for q, name in enumerate(names):
            if name in (None, "8"):
                continue
            for i in range(20):
                rev = name[0] == "-"
                j = 19 - i if rev else i
                a, b = boundary(q, i), boundary(q, i + 1)
                if rev != (j == 19):
                    a, b = b, a
                raw = lookup.pop((name.lstrip("-"), j))
                yield f, a, b, [(F(x, 1 << 42), F(y, 1 << 42)) for x, y in raw]
    assert not lookup


def vertices(d):
    """Rotated edge vectors, up to a common sign, have length scale 2|K|."""
    knots = list(map(F, d["knots"]))
    for (f, i, j), (_, lo, hi, metrics) in d["cells"]:
        for vs, (abc, ell, j0, j1) in zip(v.triangles(i, j), metrics, strict=True):
            a, b, c = map(F, abc)
            ell, j0, j1 = map(F, (ell, j0, j1))
            xy = [(knots[s], knots[t]) for s, t in vs]
            g = [(xy[k - 1][1] - xy[k - 2][1], xy[k - 2][0] - xy[k - 1][0]) for k in range(3)]
            area = abs(g[0][0] * g[1][1] - g[0][1] * g[1][0]) / 2
            z = [(a * x + b * y, c * y) for x, y in g]
            assert area > 0 and 0 < ell * a * c <= 1 and 0 < j0 <= j1
            yield f, i, j, vs, z, area, a * c, ell, j0, j1, list(map(F, lo))


class Input:
    def __init__(self, root):
        self.d = d = v.load_data(Path(root) / CERT)
        self.rows = json.loads((BAND / "moments.json").read_bytes())
        self.topo = v.topology(d)
        v.audit_complex(d, self.topo)
        self.caps = v.cap_check(d)
        self.ref = v.local_data(d, self.caps, False)

    def verify(self, root):
        patch.check_bridge(self.d)
        c, _, _ = geometry.pins(self.d, Path(root))
        geometry.pack_verify(self.rows, geometry.collect(BAND, self.d, c))
        self.mu = geometry.input_bounds(self.d, Path(root), self.rows)
        self.base = patch.local(self.d, self.ref, self.caps, self.rows, self.mu)
        self.local = patch.local(
            self.d, self.ref, self.caps, self.rows, self.mu, delta=DELTA, eps=EPS
        )
        assert geometry.BITS == 42
        assert (EG, EM, JREL) == (F(".000010624"), F(".001209"), F(".000002062"))
        assert self.local[-1] < F(".000259566")
        assert self.mu[0] < F(".009461") and self.mu[1] < F(".015820") and not self.mu[2]
        # a_K in #393, including the original conservative charge for bulk error.
        # Moving delta up from .19 only increases a_K.
        assert DELTA >= F(".19") and EPS == F(".007")
        assert all(
            EG + patch.bulk(f, a)[0] < F(".01")
            for f, caps in enumerate(self.caps)
            for a, *_ in caps
        )
