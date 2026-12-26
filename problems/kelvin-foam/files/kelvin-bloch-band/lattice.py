"""Unwrapped incidence, inversion sectors and Laurent assembly.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See accompanying record.
No numerical coordinates are inferred from the symbolic incidence codes.
"""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from itertools import combinations, permutations, product

from patch import PITCH, v

N = 296
O = (0, 0, 0)
LABELS = v.CENTERS[:8]


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def minus(a):
    return tuple(-x for x in a)


def shift(p, ref):
    q = tuple((100 + x - y) // 200 for x, y in zip(ref, p))
    assert max(abs(x + 200 * t - y) for x, t, y in zip(p, q, ref)) < 100
    return q


def deck(p, h):
    return tuple(x + 200 * t for x, t in zip(p, h))


def mod(p):
    return tuple(x % 200 for x in p)


def prototypes():
    # Same symbolic sites as kelvin-odd-gap, now in Z^3 (no period reduction
    # until the patch is given a single common anchor).
    A, U, D, S = (0, 29, 62), (39, 39, 39), (0, 50, 100), (0, 0, 63)
    seeds = [
        (((62, 0, 29), S, U, A), (LABELS[0], LABELS[2])),
        (((50, 50, 50), D, U, A), (LABELS[2], LABELS[6])),
        (((0, 0, 100), D, S, A), ((-50, 0, 100), LABELS[2])),
    ]
    ans = {}
    for perm in permutations(range(3)):
        t = 100 * (sum(x > y for x, y in combinations(perm, 2)) % 2)
        for signs in product((-1, 1), repeat=3):

            def act(p, t=t, perm=perm, signs=signs):
                return tuple(t + s * p[j] for j, s in zip(perm, signs))

            for f, (corners, sites) in enumerate(seeds):
                base = act(corners[0])
                diff = sub(base, mod(base))
                face = tuple(sub(act(q), diff) for q in corners)
                cells = sorted(sub(act(q), diff) for q in sites)
                assert ans.setdefault(face, (f, cells)) == (f, cells)
    assert len(ans) == 120
    return ans


def rank_witness(graph):
    # Finite walks from 0 to every site at home and to its three unit copies.
    targets = {(i, O) for i in range(8)} | {(0, h) for h in permutations((1, 0, 0))}
    seen = {(0, O)}
    Q = deque([(0, O, 0)])
    while Q:
        x, t, r = Q.popleft()
        targets.discard((x, t))
        if not targets:
            print("Eight sites and three deck generators, walk lengths <=", r)
            return
        assert r < 10
        for y, h in graph[x]:
            a = sub(t, minus(h))
            if (y, a) not in seen:
                Q.append((y, a, r + 1))
                seen.add((y, a))
    raise AssertionError("disconnected")


class Mesh:
    def __init__(self, d):
        check = prototypes()
        graph = defaultdict(set)
        records = []
        fibers = defaultdict(dict)
        occurrences = defaultdict(list)
        oriented = {
            (tuple(map(tuple, V)), q): (tuple(map(tuple, edge)), rev)
            for (V, q), (edge, rev) in d["oriented_links"]
        }
        assert len(oriented) == 480
        for vertices, (f, pair) in d["patches"]:
            V = tuple(map(tuple, vertices))
            x = V[0]
            a, b = pair
            assert 0 <= a < b < 8
            c, h = [shift(LABELS[u], x) for u in pair]
            VV = tuple(deck(p, shift(p, x)) for p in V)
            centers = [deck(LABELS[u], t) for u, t in zip(pair, [c, h])]
            assert check.pop(VV) == (f, sorted(centers))
            assert sum(x * x for x in sub(*centers)) == [12500, 15000, 10000][f]
            graph[a].add((b, sub(h, c)))
            graph[b].add((a, sub(c, h)))
            links = []
            for q, (i, j) in enumerate(v.ENDS):
                name = v.TRACE[f][q] or ""
                rev = name.startswith("-")
                if rev:
                    i, j = j, i
                key = V[i], V[j]
                assert oriented.pop((V, q)) == (key, rev)
                g = shift(V[i], x)
                assert sub(VV[j], VV[i]) == sub(deck(V[j], shift(V[j], V[i])), V[i])
                for u, t in zip(pair, [c, h]):
                    assert fibers[key].setdefault(u, sub(t, g)) == sub(t, g)
                links.append((key, g))
                occurrences[key].append((a, b, name.lstrip("-")))
            records.append((f, a, b, links, c, h))
        assert not check and not oriented
        # Each Z14 receives two full F1 faces from each of the two Z12s.
        # This also certifies the nonzero-flux pressure contrast in the text.
        assert Counter((a, b) for f, a, b, *_ in records if f == 0) == {
            (a, b): 4 for a in (0, 1) for b in range(2, 8)
        }
        # The two opposite Z14 chambers on each axis share precisely
        # two F3 faces. No other sheet is incident on both of them.
        for pair in [(2, 3), (4, 5), (6, 7)]:
            assert Counter(f for f, a, b, *_ in records if (a, b) == pair) == {2: 8}
        rank_witness(graph)
        # Correction potential h for a transverse y shear. Count patches
        # with multiplicity h^2, converting halves and quarters to faces.
        p = (0, 0, 0, 0, 1, -1, 0, 0)
        assert LABELS[4:6] == [(100, 50, 0), (100, 150, 0)]
        assert [
            sum((p[a] - p[b]) ** 2 for j, a, b, *_ in records if j == f)
            for f in range(3)
        ] == [2 * 8, 2 * 16, 4 * 8]
        self.fibers = {key: sorted(val) for key, val in fibers.items()}
        self.idx = {}
        self.pos = []
        kinds = Counter()
        for key, labels in sorted(self.fibers.items()):
            assert key[::-1] not in self.fibers
            pairs = sorted((a, b) for a, b, _ in occurrences[key])
            assert pairs == (
                [tuple(labels)] * 2
                if len(labels) == 2
                else list(combinations(labels, 2))
            )
            kinds[tuple(sorted(m for _, _, m in occurrences[key]))] += 1
            x, y = key
            y = deck(y, shift(y, x))
            pos = sub(x, minus(y))  # denominator 400, in period units
            for u in labels[:-1]:
                self.idx[key, u] = len(self.pos)
                self.pos.append(pos)
        assert kinds == {
            ("", ""): 72,
            ("12", "12", "flat12"): 24,
            ("24", "24", "flat24"): 24,
            ("2", "a", "b"): 48,
            ("8", "8", "8"): 16,
        }
        assert len(self.idx) == N
        self.patches = [
            (tuple(map(tuple, V)), f, tuple(pair)) for V, (f, pair) in d["patches"]
        ]
        self.forms = []
        self.incident = [[] for i in range(8)]
        for f, a, b, links, c, h in records:
            self.incident[a].append(f)
            self.incident[b].append(f)
            sides = [
                [
                    (self.idx[key, u], s, g)
                    for u, s in [(a, 1), (b, -1)]
                    if (key, u) in self.idx
                ]
                for key, g in links
            ]
            sides.append([(N + a, 1, c), (N + b, -1, h)])
            self.forms.append((f, sides))

    def parity(self, sign):
        # Store a basis of the chosen inversion eigenspace by rows.
        def inv(u):
            return LABELS.index(mod(minus(LABELS[u])))

        basis = [defaultdict(int) for _ in range(N + 8)]
        n = 0
        for key, labels in sorted(self.fibers.items()):
            other = tuple(mod(minus(p)) for p in key)
            assert other != key and sorted(map(inv, labels)) == self.fibers[other]
            if key > other:
                continue
            for a in labels[:-1]:
                basis[self.idx[key, a]][n] = 1
                for b in self.fibers[other][:-1]:
                    k = sign * (
                        int(b == inv(a)) - int(self.fibers[other][-1] == inv(a))
                    )
                    if k:
                        basis[self.idx[other, b]][n] = k
                n += 1
        assert n == 148
        for a in range(8):
            b = inv(a)
            if a < b or (a == b and sign == 1):
                basis[N + a][n] = 1
                basis[N + b][n] = sign
                n += 1
        assert n == (153 if sign == 1 else 151)
        # Confirm restriction in the oriented trace convention.
        for (V, u), values in self.idx.items():
            other = tuple(mod(minus(p)) for p in V)
            ref = self.fibers[V][-1]
            row = defaultdict(int)
            for a, s in [(inv(u), 1), (inv(ref), -1)]:
                if (other, a) in self.idx:
                    for col, val in basis[self.idx[other, a]].items():
                        row[col] += s * val
            assert {k: x for k, x in row.items() if x} == {
                k: sign * x for k, x in basis[values].items()
            }
        return basis, n

    def gamma_matrix(self, S, sign, p, sector=None):
        # Raw pressure penalty p ||C_h||^2, no graph inverse.
        basis, n = self.parity(sign)
        K = defaultdict(F)
        for f, rows in self.forms:
            forms = []
            for row in rows:
                cf = defaultdict(int)
                for a, w, _ in row:
                    for j, c in basis[a].items():
                        cf[j] += w * c
                forms.append(cf)
            for i, j in product(range(5), repeat=2):
                for u, x in forms[i].items():
                    for z, y in forms[j].items():
                        if u >= z:
                            K[u, z] += x * y * S[f][i][j]
        if p is None:
            # No trial pressure at all, not a small positive penalty.
            assert sector == "xy" and sign == 1
            n = 148
            K = defaultdict(F, {k: x for k, x in K.items() if k[0] < n})
        else:
            assert p > 0
            for row in basis[N:]:
                for i, c in row.items():
                    assert len(row) == 1
                    K[i, i] -= c * c / p
        if sector is not None:
            assert sign == 1 and sector in ("xyz+", "xy")
            self.symmetry_squares(K, basis, sector)
        return K, n

    def symmetry_squares(self, K, basis, sector):
        """Add squares vanishing on the indicated Gamma traces.

        Use oriented differences (one per patch side), so the choice of
        reference potential on each edge has no effect. Check the patch
        permutation and the side ordering for each group generator.
        """
        reflections = (1, 1, 1) if sector == "xyz+" else (-1, -1, 1)
        generators = [
            ((0, 1, 2), tuple(1 - 2 * (i == j) for j in range(3)), 0, chi)
            for i, chi in enumerate(reflections)
        ]
        if sector == "xy":
            generators.append(((1, 0, 2), (1, 1, 1), 100, 1))
        for perm, signs, shift0, chi in generators:

            def act(v, perm=perm, signs=signs, shift0=shift0):
                return mod(tuple(shift0 + h * v[i] for h, i in zip(signs, perm)))

            labels = [LABELS.index(act(x)) for x in LABELS]
            assert sorted(labels) == list(range(8))
            assert sorted(
                (tuple(map(act, V)), f, tuple(sorted((labels[b], labels[c]))))
                for V, f, (b, c) in self.patches
            ) == sorted(self.patches)
            for edge, cells in self.fibers.items():
                other = tuple(map(act, edge))
                assert sorted(labels[b] for b in cells) == self.fibers[other]
                for b, c in combinations(cells, 2):
                    row = defaultdict(int)
                    for key, u, s in (
                        (other, labels[b], 1),
                        (other, labels[c], -1),
                        (edge, b, -chi),
                        (edge, c, chi),
                    ):
                        if (key, u) in self.idx:
                            for j, y in basis[self.idx[key, u]].items():
                                assert 0 <= j < 148
                                row[j] += s * y
                    for i, x in row.items():
                        for j, y in row.items():
                            if i >= j:
                                K[i, j] += 8 * x * y

    def gamma(self, S, sign, p, extra, sector=None):
        K, n = self.gamma_matrix(S, sign, p, sector)
        r = n - 148 + extra
        cnt, _, m = v.inertia_bound({k: t * 32 for k, t in K.items() if t}, n, r)
        print(
            "  Gamma inversion",
            sign,
            sector or "all",
            "dim",
            n,
            "LDL negatives",
            cnt,
            "margin",
            float(m),
        )
        return K, n

    def polynomial(self, S):
        # Use a scalar diagonal upper bound for the pressure block.
        # Integer harmonics have common denominator 2^PITCH * D.
        mult = 1 << PITCH
        K, W = defaultdict(int), defaultdict(int)
        bounds = [0] * 8
        for f, forms in self.forms:
            for i, j in product(range(4), range(5)):
                x = mult * S[f][i][j]
                assert x.denominator == 1
                for u, a, g in forms[i]:
                    for z, b, h in forms[j]:
                        (K if j < 4 else W)[u, z, sub(h, g)] += a * b * x.numerator
            val = -2 * mult * S[f][4][4]
            assert val > 0 and val.denominator == 1
            for u, _, _ in forms[-1]:
                bounds[u - N] += val.numerator
        D = max(bounds)
        H = defaultdict(int, {key: x * D for key, x in K.items()})
        columns = defaultdict(list)
        for (i, j, t), x in W.items():
            if x:
                columns[j].append((i, t, x))
        for vec in columns.values():
            for i, g, x in vec:
                for j, h, y in vec:
                    H[i, j, sub(g, h)] += x * y
        H = {key: z for key, z in H.items() if z}
        assert all(H[j, i, minus(t)] == z for (i, j, t), z in H.items())
        print("  harmonics", len(H), "D", D / mult)
        return H, D * mult

    def controls(self, S, H, den):
        # Close the actual forms on cyclic covers, test real waves there,
        # including a non-real third root and fourth root. Evaluate the
        # pressure test W* x directly by differences, before squaring.
        scale = 1 << PITCH
        D = den // scale
        x = [(541 * i * i + 37 * i + 5) % 41 - 20 for i in range(N)]
        y = [(17 * i * i + 63 * i + 1) % 53 - 26 for i in range(N)]
        for wave, direction in [
            ([2, -1, -1], (1, -1, 0)),
            ([1, 0, -1, 0], (1, 2, -1)),
            ([1, -1], (1, 1, 1)),
        ]:
            m = len(wave)

            def shiftval(t, direction=direction):
                return sum(a * b for a, b in zip(t, direction))

            # Mix the real wave and a translate, so that a reversed Laurent
            # frequency cannot hide in the even autocorrelation of one wave.
            test = [
                [x[i] * wave[r] + y[i] * wave[(r + 1) % m] for r in range(m)]
                for i in range(N)
            ]
            energy = 0
            W = defaultdict(int)
            no_deck = defaultdict(int)
            for r in range(m):
                for f, forms in self.forms:
                    a = [
                        sum(s * test[j][(r + shiftval(g)) % m] for j, s, g in row)
                        for row in forms[:4]
                    ]
                    for j, s, g in forms[-1]:
                        val = s * sum(int(scale * S[f][i][4]) * a[i] for i in range(4))
                        W[j, (r + shiftval(g)) % m] += val
                        no_deck[j, r] += val
                    energy += sum(
                        a[i] * a[j] * int(scale * S[f][i][j])
                        for i, j in product(range(4), repeat=2)
                    )
            direct = D * energy + sum(t * t for t in W.values())
            cor = [sum(wave[i] * wave[(i + j) % m] for i in range(m)) for j in range(m)]

            def predicted(sign, cor=cor, m=m, shiftval=shiftval):
                val = 0
                for (i, j, h), coef in H.items():
                    delta = sign * shiftval(h)
                    val += coef * (
                        (x[i] * x[j] + y[i] * y[j]) * cor[delta % m]
                        + x[i] * y[j] * cor[(delta + 1) % m]
                        + y[i] * x[j] * cor[(delta - 1) % m]
                    )
                return val

            calc = predicted(1)
            wrong = predicted(0)
            reversed_phase = predicted(-1)
            no_pressure_shift = D * energy + sum(v * v for v in no_deck.values())
            assert direct == calc and direct != wrong and direct != no_pressure_shift
            assert (direct == reversed_phase) == (m == 2)
            print(
                "  real cyclic cover",
                m,
                "omitted pressure / all shifts / reversed phase",
                direct - no_pressure_shift,
                direct - wrong,
                direct - reversed_phase,
            )
