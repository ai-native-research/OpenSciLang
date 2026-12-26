"""Local inequalities for flat A15. See local.md for the proof.
Original attachment by dainuofei, CC BY 4.0. Python 3.9+ standard library.
Run with assertions enabled, e.g. python3 -BS certificate.py.
"""

from collections import Counter

from a15 import AXES, D, T, bounds, build, cycle, dot, mean, sq, sub
from exact import I, K, positive, solve, sqrt_int

# The ordered reference pentagons, in lexicographic triple numbering.
SEEDS = {"A": (D, 0, (3, 1, 0, 2, 4)), "B": (T, 1, (6, 0, 1, 7, 8))}
LINEAR = {"A": ("03", "12", "14"), "B": ("01", "03", "04")}
# Rational coefficients, in units of 1/10000. No optimization at run time.
PRODUCT = {
    "A": {
        "0104": 127,
        "0114": 275,
        "0202": -125,
        "0203": 53,
        "0204": 96,
        "0213": 42,
        "0304": -44,
        "0314": -181,
        "0404": -284,
        "0424": -162,
        "0434": -24,
        "1212": -101,
        "1414": -82,
        "1424": -15,
    },
    "B": {"0103": 91, "0114": -21, "0123": 83, "0124": 175, "0303": 54, "0313": -19, "0314": 902},
}
# Planarity multipliers: prototype face and marked vertex to average.
MARKS = {"D": [(0, 4)], "T": [(0, 0), (1, 6), (1, 0), (3, 12)]}
NAMES = (
    "pD",
    "pT",
    "A03",
    "A12",
    "A14",
    "B01",
    "B03",
    "B04",
    "D0.4",
    "T0.0",
    "T1.6",
    "T1.0",
    "T3.12",
)


# Sparse scalar linear forms in the 3*vertex_count coordinates of displacement.
def lin(weights, rows):
    f = {}
    for w, row in zip(weights, rows):
        for i, a in row.items():
            f[i] = f.get(i, 0) + w * a
    return f


def var(v, j):
    return {3 * v + j: K(1)}


def box(f):
    return {i: a.box() for i, a in f.items()}


def components(weights, face):
    return [lin(weights, (var(a, j) for a in face)) for j in AXES]


def vector_area_linear(t, face):
    """B_1 = sum u_i cross (X_next-X_prev) / 2."""
    e = [sub(t.x[face[(k + 1) % len(face)]], t.x[face[k - 1]]) for k in range(len(face))]
    L = []
    for i in AXES:
        row = {}
        for a, v in zip(face, e):
            row[3 * a + (i - 2) % 3] = v[i - 1] / 2
            row[3 * a + (i - 1) % 3] = -v[i - 2] / 2
        L.append(row)
    return L


def volume_linear(t, i):
    face = t.faces[i]
    b = vector_area_linear(t, face)
    x = mean([t.x[a] for a in face])
    u = components([K(1) / len(face)] * len(face), face)
    return lin([K(1) / 3] * 2, [lin(x, b), lin(t.B[i], u)])


def marks(t):
    """For each multiplier, collect its orbit on marked faces."""
    out = [{} for _ in t.faces]
    for i, a in MARKS[t.gname]:
        name = f"{t.gname}{i}.{a}"
        images = {}
        for F, V in t.maps:
            j = F[i]
            images.setdefault(j, set()).add(t.faces[j].index(V[a]))
        for j, s in images.items():
            P = t.P[j]
            out[j][name] = [sum(P[k][b] for k in s) / len(s) for b in range(len(P))]
    return out


def copies(cells, t):
    """One signed copy for each group element carrying a side to t."""
    for name, (p, i, a) in SEEDS.items():
        u = cells[p]
        assert set(a) == set(u.faces[i])
        v, _, b = u.partner(cells, i, list(a))
        for src, seq, sign in ((u, a, 1), (v, b, -1)):
            if t.p == src.p:
                for _, V in t.maps:
                    yield name, [V[k] for k in seq], sign


def pairing(cells):
    """Match whole ordered signatures, so cancellation holds for every Y."""
    accounts = {}
    for t in cells.values():
        by_face = [Counter() for _ in t.faces]
        for name, seq, sign in copies(cells, t):
            f = next(i for i, face in enumerate(t.faces) if set(seq) == set(face))
            by_face[f][name, tuple(seq), sign] += 1
        accounts[t.p] = by_face
    for t in cells.values():
        for i, face in enumerate(t.faces):
            other, j, image = t.partner(cells, i)
            rename = dict(zip(face, image))
            opposite = Counter()
            for (name, seq, sign), count in accounts[t.p][i].items():
                opposite[name, tuple(rename[a] for a in seq), -sign] += count
            assert opposite == accounts[other.p][j]
            assert sum(opposite.values()) == (0 if len(face) == 6 else 2)


def distance(t, seq, pair):
    a, b = [seq[int(k)] for k in pair]
    rows = components([K(1), K(-1)], [a, b])
    return lin(sub(t.x[a], t.x[b]), rows), rows


def stationary(cells, verbose=True):
    """Solve 13 equations and check all 132 identities in the cubic field.
    The three right sides represent 1/sqrt(4), 1/sqrt(5), 1/sqrt(6).
    """
    pairing(cells)
    A, B, sel = [], [], []
    choices = {"D": [(0, "xz"), (2, "x")], "T": [(0, "xy"), (1, "xyz"), (6, "xy"), (7, "xyz")]}
    for t in cells.values():
        sel.extend(len(A) + 3 * v + "xyz".index(j) for v, js in choices[t.gname] for j in js)
        col = {n: {} for n in NAMES}
        rhs = [{}, {}, {}]
        key = "p" + t.gname
        for i, marked in enumerate(marks(t)):
            face, r = t.faces[i], t.r[i]
            col[key] = lin([1, 1], [col[key], volume_linear(t, i)])
            for n, coeff in marked.items():
                row = lin(t.B[i], components(coeff, face))
                col[n] = lin([1, 1], [col[n], row])
            j = sq(r) - 4
            row = lin(r, vector_area_linear(t, face))
            rhs[j] = lin([1, -K(1) / 2], [rhs[j], row])
        for name, seq, sign in copies(cells, t):
            for ij in LINEAR[name]:
                row, _ = distance(t, seq, ij)
                n = name + ij
                col[n] = lin([1, K(sign) / 2], [col[n], row])
        for j in range(3 * len(t.x)):
            A.append([col[n].get(j, K()) for n in NAMES])
            B.append([b.get(j, K()) for b in rhs])
    assert len(A) == 132 and len(sel) == 13
    X = solve([A[i] for i in sel], [B[i] for i in sel])
    assert all([dot(row, v) for v in zip(*X)] == b for row, b in zip(A, B))
    values = {
        n: sum(x.box() / sqrt_int(i + 4) for i, x in enumerate(row)) for n, row in zip(NAMES, X)
    }
    if verbose:
        print("Stationarity: rank 13, 132 x 3 exact identities")
        for k in NAMES:
            print(" ", k, values[k].digits(12))
    return values


class Quadratic:
    """Accumulate u^T H u by its lower triangle, including half cross terms."""

    def __init__(self, count):
        self.H = [[I(0)] * (i + 1) for i in range(count)]

    def entry(self, i, j, w):
        if i < j:
            i, j = j, i
        self.H[i][j] += w if i == j else w / 2

    def product(self, w, a, b):
        for i, x in a.items():
            for j, y in b.items():
                self.entry(i, j, w * x * y)

    def norm(self, w, rows):
        for row in rows:
            self.product(w, row, row)

    def identity(self, w):
        for j in range(len(self.H)):
            self.entry(j, j, w)

    def cross_area(self, face, coeff):
        for a, b in cycle(face):
            for k, z in enumerate(coeff):
                i, j = (k - 2) % 3, (k - 1) % 3
                self.entry(3 * a + i, 3 * b + j, z / 2)
                self.entry(3 * a + j, 3 * b + i, -z / 2)


def face_terms(H, t, i, weights, values, r, alpha, use_cycle):
    face, b, d = t.faces[i], t.B[i], t.r[i]
    m, f = len(face), sq(d)
    normal = [I(x) / sqrt_int(f) for x in d]
    area = dot(b, d).box() / sqrt_int(f)
    z = mean([t.x[a] for a in face])
    p = values["p" + t.gname]
    coeff = [p / (3 * m)] * m
    for name, row in weights.items():
        coeff = [x + values[name] * y.box() for x, y in zip(coeff, row)]
    C = components_interval(coeff, face)
    B = [box(h) for h in vector_area_linear(t, face)]
    T1 = [lin([1, -I(a) / f], [h, lin(d, B)]) for a, h in zip(d, B)]
    M, mu = (I(a) / 100 for a in bounds(f))
    L = area + M * r + r * r / 2
    # B_2*(n/2 + C_0), B_1*C_1.
    H.cross_area(face, [n / 2 + p * x.box() / 3 for n, x in zip(normal, z)])
    for u, v in zip(B, C):
        H.product(I(1), u, v)
    # The same inequality for r=0 gives the unpenalized Taylor coefficient.
    H.norm(1 / (4 * L), T1)
    # The cyclic difference improves only the cubic B_2.W estimate.
    sigma = (I(119) / 125 if m == 5 else I(87) / 100) if use_cycle else I(1)
    H.norm(-10 * sigma * r / 4, [lin([1, 1 / (2 * L)], [v, w]) for v, w in zip(C, T1)])
    # D_f = sum |u_j - mean(u)|^2. Also charge the planarity penalty error.
    cost = -sigma * r / 40 - alpha * r * r / (4 * mu)
    for a in face:
        for k in AXES:
            H.entry(3 * a + k, 3 * a + k, cost)
    H.norm(-m * cost, components_interval([I(1) / m] * m, face))
    for row in t.P[i]:
        P = components_interval([x.box() for x in row], face)
        H.norm(alpha, [lin(normal, P)])


def components_interval(weights, face):
    return [{3 * a + k: x for a, x in zip(face, weights)} for k in AXES]


def transfers(H, t, cells, values, r, with_products):
    for name, seq, sign in copies(cells, t):
        pair_cache = {}

        def pair(key, pair_cache=pair_cache, seq=seq):
            if key not in pair_cache:
                l, h = distance(t, seq, key)
                pair_cache[key] = box(l), [box(v) for v in h]
            return pair_cache[key]

        for key in LINEAR[name]:
            _, h = pair(key)
            H.norm(sign * values[name + key] / 4, h)
        if with_products:
            for key, a in PRODUCT[name].items():
                l, h = pair(key[:2])
                g, v = pair(key[2:])
                H.product(I(sign * a) / 20000, l, g)
                loss = -I(abs(a)) * r / 40000
                H.norm(loss, [l, g])
                H.norm(loss * (1 + r) / 2, h + v)


def rigid(t):
    trans = components([K(1)] * len(t.x), range(len(t.x)))
    rot = [{}, {}, {}]
    for a, x in enumerate(t.x):
        for k in AXES:
            rot[k][3 * a + (k - 1) % 3] = x[k - 2]
            rot[k][3 * a + (k - 2) % 3] = -x[k - 1]
    return trans + rot


def matrix(
    cells,
    t,
    values,
    r,
    alpha,
    beta,
    gain,
    with_products=True,
    gauge=True,
    volume_bound=2,
    use_cycle=False,
):
    assert volume_bound in (1, 2) and type(use_cycle) is bool
    H = Quadratic(3 * len(t.x))
    for i, w in enumerate(marks(t)):
        face_terms(H, t, i, w, values, r, alpha, use_cycle)
    transfers(H, t, cells, values, r, with_products)
    V = lin([1] * len(t.faces), [volume_linear(t, i) for i in range(len(t.faces))])
    H.norm(beta, [box(V)])
    H.identity(-(volume_bound**2) * beta * r * r - gain)
    if gauge:
        H.norm(I(1) / 5, [box(u) for u in rigid(t)])
    return H.H


def certify(cells, values):
    # radius, planarity penalty, volume penalty, gain.
    for t in cells.values():
        options = [
            (I(0), I(10), I(1), I(1) / 50),
            (I(1) / 40, I(4), I(6) / 100, I(3) / 250),
            (
                I(1) / 20,
                I(17) / 10 if t.p == D else I(2),
                I(3 if t.p == D else 4) / 100,
                I(1) / 500,
            ),
        ]
        for label, (r, alpha, beta, g) in zip(
            ("tangent +0.020", "r=0.025 +0.012", "r=0.050 +0.002"), options
        ):
            h = matrix(cells, t, values, r, alpha, beta, g)
            positive(h, t.gname + " " + label)
        # Keep the original radius-1/20 test as a control. Each refinement
        # below uses the same multipliers, penalties and transfer polynomial.
        r, alpha, beta, _ = options[-1]
        for cycle_bound, gain, label in (
            (False, I(1) / 400, "volume +0.0025"),
            (True, I(3) / 1000, "volume+cycle +0.003"),
        ):
            h = matrix(
                cells, t, values, r, alpha, beta, gain, volume_bound=1, use_cycle=cycle_bound
            )
            positive(h, t.gname + " r=0.050 " + label)


if __name__ == "__main__":
    prototype = build()
    certify(prototype, stationary(prototype))
