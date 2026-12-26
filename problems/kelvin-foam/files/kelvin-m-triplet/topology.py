"""Labelled 64-chamber torus, oriented patch orbits, trace and flux constraints.

The small integer corner triples encode labels only. No metric calculation uses
their numerical values. See Jeong v2 sections 2.1 and B.1 and proof.md section 2.
"""

from collections import Counter, defaultdict, deque
from itertools import combinations, permutations, product

from inputs import Q, raw

M = (1, 1, 0)
LEAD, PAIR, FOURTH, GUARD = "+-+", "++-", "+--", "-++"
FURTHER, OTHER = "-+-", "+++"
SECTORS = tuple("".join(x) for x in product("+-", repeat=3))

# Position symbols in units 1/100, never used for lengths, areas or angles.
A, U, S, Dm = (0, 29, 62), (39, 39, 39), (0, 0, 63), (0, 50, 100)
F = [((A[2], A[0], A[1]), S, U, A), ((50, 50, 50), Dm, U, A), ((0, 0, 100), Dm, S, A)]
pairs = [((0, 0, 0), (50, 0, 100)), ((50, 0, 100), (0, 100, 50)), ((-50, 0, 100), (50, 0, 100))]
sites = [
    (0, 0, 0),
    (100, 100, 100),
    (50, 0, 100),
    (150, 0, 100),
    (100, 50, 0),
    (100, 150, 0),
    (0, 100, 50),
    (0, 100, 150),
]
units = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
zero = (0, 0, 0)
idp = (0, 1, 2)
ones = (1, 1, 1)
shifts = sorted(product(range(2), repeat=3), key=lambda h: h[0] + 2 * h[1] + 4 * h[2])
centers = [tuple(x[i] + 200 * h[i] for i in range(3)) for h in shifts for x in sites]
number = {c: i for i, c in enumerate(centers)}
# -1 denotes that the shared parameter increases in the other direction.
SIDES = [(0, 1), (0, 2), (1, 3), (2, 3)]
names = [("", "a", "12", "-b"), ("", "8", "24", "-2"), ("", "", "flat24", "flat12")]
knots = [(i * 21, i, 420 + i, 20 + 21 * i) for i in range(21)]


def shift(pt, h):
    return tuple((x + 200 * y) % 400 for x, y in zip(pt, h))


def motion(p=idp, s=ones, h=zero, translate=True):
    odd = sum(i > j for i, j in combinations(p, 2)) % 2
    off = 100 * odd * int(translate)
    return lambda pt: tuple((s[j] * pt[i] + off + 200 * h[j]) % 400 for j, i in enumerate(p))


def mod222(p):
    return tuple(x % 200 for x in p)


def facekey(key, g):
    return tuple(map(g, key))


def action(k, g):
    u = facekey(k, g)
    f, a, b = charts[k]
    x, y = number[g(centers[a])], number[g(centers[b])]
    assert charts[u] == (f, min(x, y), max(x, y))
    return u, 1 if x < y else -1


def generate():
    charts = {}
    for p, s, h in product(permutations(range(3)), product([-1, 1], repeat=3), shifts):
        g = motion(p, s, h)
        for f, seed in enumerate(F):
            u = facekey(seed, g)
            a, b = sorted(number[g(c)] for c in pairs[f])
            assert charts.setdefault(u, (f, a, b)) == (f, a, b)
    assert Counter(f for f, a, b in charts.values()) == {0: 384, 1: 384, 2: 192}
    # Check at base level without selecting lifts by proximity.
    norm = {facekey(k, mod222): (f, *sorted((a % 8, b % 8))) for k, (f, a, b) in charts.items()}
    assert len(norm) == 120
    assert norm == {tuple(map(tuple, k)): (f, *sorted(ab)) for k, (f, ab) in raw("goal")["patches"]}
    occ = defaultdict(list)
    for k, (f, a, b) in charts.items():
        for q, (u, v) in enumerate(SIDES):
            if names[f][q].startswith("-"):
                u, v = v, u
            occ[k[u], k[v]].append((k, q))
    assert len(occ) == 1472
    for e, inc in occ.items():
        assert e[::-1] not in occ
        cp = sorted(charts[k][1:] for k, q in inc)
        ij = sorted({t for xy in cp for t in xy})
        if len(inc) == 2:
            assert len(ij) == 2 and cp[0] == cp[1]
        else:
            assert len(inc) == 3 and cp == list(combinations(ij, 2)) and len(ij) == 3
    return charts, occ


charts, occ = generate()
ordered = sorted(charts)
mirrors = [motion(s=tuple(1 - 2 * i for i in h)) for h in units]
deck = [motion(h=h) for h in units]
gens = mirrors + deck
acts = [{k: action(k, g) for k in ordered} for g in gens]
volops = [[number[g(p)] for p in centers] for g in gens]


def eliminate(rows, labels):
    """Homogeneous row equations over Q. Return each coordinate in free variables."""
    piv = {}
    for row in rows:
        w = Counter()
        for i, a in row:
            w[i] += Q(a)
        v = {i: a for i, a in w.items() if a}
        while v:
            k = min(v)
            a = v[k]
            if k not in piv:
                piv[k] = {i: z / a for i, z in v.items()}
                break
            for i, z in piv[k].items():
                v[i] = v.get(i, 0) - a * z
                if not v[i]:
                    del v[i]
    ans = {}
    count = 0
    for k in sorted(labels, reverse=True):
        if k not in piv:
            ans[k] = {count: 1}
            count += 1
        else:
            term = Counter()
            for j, z in piv[k].items():
                if k != j:
                    for i, y in ans[j].items():
                        term[i] -= z * y
            ans[k] = {i: int(z) if z.denominator == 1 else z for i, z in term.items() if z}
    for row in rows:
        v = Counter()
        for i, a in row:
            for j, b in ans[i].items():
                v[j] += a * b
        assert not any(v.values())
    return ans, count


def rt(ss):
    return tuple(1 if a == "+" else -1 for a in ss)


def sector(t, s, swap=None):
    """Build one real character. Blocks store key, type, multiplicity/4,
    four signed trace maps and the pressure difference on this orientation.
    """
    assert len(s) == 3 and set(s) <= set("+-") and t == M
    char = rt(s) + tuple(1 - 2 * q for q in t)
    group = acts
    vol_group = volops
    if swap is not None:
        assert swap in (-1, 1) and s[0] != s[1]
        exch = motion((1, 0, 2))
        group = acts + [{k: action(k, exch) for k in ordered}]
        vol_group = volops + [[number[exch(z)] for z in centers]]
        char += (swap,)
    # Signed BFS on chart variables. Odd stabilizers force the field to zero.
    belong = {}
    parts = []
    for k in ordered:
        if k in belong:
            continue
        members = {k: 1}
        todo = deque([k])
        ok = True
        while todo:
            u = todo.popleft()
            for a, h in zip(group, char, strict=True):
                v, ori = a[u]
                z = members[u] * h * ori
                if v not in members:
                    members[v] = z
                    todo.append(v)
                elif members[v] != z:
                    ok = False
        n = len(parts)
        for m, z in members.items():
            belong[m] = (n, z if ok else 0)
        parts.append((k, len(members), ok))
    rows = []
    for inc in occ.values():
        row = []
        for j, (k, q) in enumerate(sorted(inc, key=lambda item: charts[item[0]][1:])):
            i, z = belong[k]
            if z:
                row.append(((i, q), z * (-1 if j == 1 else 1)))
        rows.append(row)
    labels = [(i, q) for i, (_, _, a) in enumerate(parts) if a for q in range(4)]
    coeff, r = eliminate(rows, labels)
    prows = [
        [(j, 1), (i, -v)]
        for perm, v in zip(vol_group, char, strict=True)
        for i, j in enumerate(perm)
    ]
    pp, p = eliminate(prows, range(64))
    blocks = []
    for i, (k, n, ok) in enumerate(parts):
        assert n % 4 == 0
        f, a, b = charts[k]
        w = {j: pp[a].get(j, 0) - pp[b].get(j, 0) for j in range(p)}
        w = {j: q for j, q in w.items() if q}
        assert ok or not w
        if ok:
            sides = [coeff[i, q] for q in range(4)]
            blocks.append((k, f, n // 4, sides, w))
    # rank on the surviving patches, M has no constant pressure
    assert eliminate([list(w.items()) for *_, w in blocks], range(p))[1] == 0
    ncr = 1160 * len(blocks) + 20 * r
    if swap is not None:
        assert all(1 <= n <= 32 for k, f, n, sides, w in blocks)
    return blocks, r, p, ncr, pp


def check_maps():
    """Verify stabilizers as affine maps on each entire boundary curve.
    Four generic probes (origin + axes) determine a signed affine motion mod 400.
    The chamber orientation may flip even for a pointwise stabilizer.
    """
    reps = {}
    for p, s, h in product(permutations(range(3)), product([-1, 1], repeat=3), shifts):
        g = motion(p, s, h)
        for seed in F:
            reps[facekey(seed, g)] = g
    cp = motion((2, 0, 1))
    # Reflection in x=0, y=0, z=1, and the half-turn about O2-D.
    mx, my = mirrors[:2]
    j = motion(s=(1, 1, -1), h=(0, 0, 1))
    o = motion((2, 1, 0), (-1, -1, -1))
    faces = Counter()

    def probe(g, r=lambda a: a):
        return tuple(g(r(a)) for a in [zero, *units])

    for ray in occ.values():
        labels = [names[charts[k][0]][q].lstrip("-") for k, q in ray]
        if "2" in labels:
            assert sorted(labels) == ["2", "a", "b"]
            basis = {
                probe(reps[k], cp if z == "a" else (lambda a: a)) for (k, _), z in zip(ray, labels)
            }
            assert len(basis) == 1
            faces["48"] += 1
        elif "8" in labels:
            g = reps[ray[0][0]]
            assert {probe(reps[k]) for k, q in ray} == {
                probe(g),
                probe(g, cp),
                probe(g, lambda a: cp(cp(a))),
            }
            faces["8"] += 1
        elif "flat12" in labels or "flat24" in labels:
            g = reps[ray[labels.index("flat12" if "flat12" in labels else "flat24")][0]]
            assert {probe(reps[k]) for k, q in ray} == {probe(g), probe(g, mx)}
            assert len({probe(reps[k]) for k, q in ray if charts[k][0] != 2}) == 2
            faces["12" if "flat12" in labels else "24"] += 1
        else:
            (k, q), (u, r) = ray
            f = charts[k][0]
            assert r == q and q in ([0, 1] if f == 2 else [0])
            a = [my, o, [j, my][q]][f]
            g = reps[k]
            assert probe(reps[u]) in (
                [probe(g, a), probe(g, lambda x, a=a: mx(a(x)))] if f == 2 else [probe(g, a)]
            )
            faces["seam" + str(f + 1)] += 1
    print("Affine arm and seam transport including ordered parameter", sorted(faces.items()))
    assert sum(faces.values()) == 1472


def check_group():
    stabilizers = [[], [], []]
    # Check for coincident unordered corners with different order.
    assert len({frozenset(k) for k in ordered}) == 960
    for p, s, h in product(permutations(range(3)), product([-1, 1], repeat=3), shifts):
        g = motion(p, s, h)
        for f, k in enumerate(F):
            if facekey(k, g) == k:
                stabilizers[f].append((p, s, h))
    assert list(map(len, stabilizers)) == [1, 1, 2]
    assert all(p == idp and s[1:] == (1, 1) and h == zero for p, s, h in stabilizers[2])
    print(
        "Ordered 64-cell patches and stabilizers",
        Counter(z[0] + 1 for z in charts.values()),
        stabilizers,
    )
    # Whole faces as connected components glued along two-trace sides.
    near = defaultdict(set)
    for inc in occ.values():
        if len(inc) == 2:
            (k, _), (j, _) = inc
            near[k].add(j)
            near[j].add(k)
    left = set(ordered)
    nf = Counter()
    while left:
        k = left.pop()
        ids = {k}
        todo = [k]
        while todo:
            for j in near[todo.pop()]:
                if j in left:
                    todo.append(j)
                    ids.add(j)
                    left.remove(j)
        assert len({charts[x] for x in ids}) == 1
        nf[charts[k][0] + 1, len(ids)] += 1
    assert nf == {(1, 2): 192, (2, 2): 192, (3, 4): 48}
    print("Whole faces and side valences", nf, Counter(len(v) for v in occ.values()))

    exch = motion((1, 0, 2))
    for k in ordered:
        u, a = action(k, exch)
        v, b = action(u, exch)
        assert (v, a * b) == action(k, motion(h=ones))
    for i, reflect in enumerate(mirrors):
        j = (1, 0, 2)[i]
        for pt in centers:
            assert exch(reflect(pt)) == shift(mirrors[j](exch(pt)), units[j])
    assert eliminate([[(a, 1), (b, -1)] for _, a, b in charts.values()], range(64))[1] == 1
    p = n = 0
    print("M sectors: sign, nonzero patch orbits, traces per segment, pressures, CR coordinates")
    for s in SECTORS:
        blocks, r, a, b, _ = sector(M, s)
        print(s, len(blocks), r, a, b)
        p += a
        n += b
    assert (p, n) == (8, 145120)


def push(field, g, orientation=True):
    out = {}
    for k, row in field.items():
        t, s = action(k, g)
        out[t] = row if s == 1 or not orientation else [-z for z in row]
    return out


def seam_errors(full):
    bad = 0
    for inc in occ.values():
        traces = []
        for k, q in sorted(inc, key=lambda x: charts[x[0]][1:]):
            vals = [full[k][p[q]] for p in knots]
            if names[charts[k][0]][q].startswith("-"):
                vals.reverse()
            traces.append(vals)
        bad += sum(
            x - y + z != 0 for x, y, z in zip(*traces, *([[0] * 21] if len(inc) == 2 else []))
        )
    return bad


def read_field(table, s):
    assert set(table) == {LEAD, PAIR, FOURTH, GUARD, FURTHER, OTHER}
    tab = table[s]
    full = {tuple(map(tuple, k)): a for k, a in tab}
    assert len(full) == len(tab) and any(any(v) for v in full.values())
    ws = sector(M, s)
    assert set(full) == {b[0] for b in ws[0]}
    assert all(len(v) == 441 and all(type(z) is int for z in v) for v in full.values())
    signs = rt(s) + (-1, -1, 1)
    todo = deque(full)
    while todo:
        k = todo.popleft()
        for g, v in zip(acts, signs):
            u, flip = g[k]
            if u not in full:
                todo.append(u)
                full[u] = [x * v * flip for x in full[k]]
    for k in ordered:
        full.setdefault(k, [0] * 441)
    check_full(full, s)
    exch = motion((1, 0, 2))
    sx = push(full, exch)
    ss = {LEAD: LEAD, PAIR: "---", FOURTH: FOURTH, GUARD: GUARD, FURTHER: FURTHER, OTHER: "--+"}[s]
    check_full(sx, ss)
    assert push(sx, exch) == full
    if s not in (PAIR, OTHER):
        assert sx == {
            k: [z * (1 if s in (LEAD, GUARD) else -1) for z in v] for k, v in full.items()
        }
    print("M", s, "swap", ss, "square +1, both copies verified")
    return full, ws


def check_full(full, s):
    signs = rt(s) + (-1, -1, 1)
    for g, v in zip(gens, signs):
        out = push(full, g)
        assert all(a == b * v for k in ordered for a, b in zip(full[k], out[k]))
    assert set(full) == set(ordered) and not seam_errors(full)
    # Require each column to vanish for fields used without a volume correction.
    vol = [[[0] * 441 for i in range(64)] for f in range(3)]
    for k, (f, i, j) in charts.items():
        for q, z in enumerate(full[k]):
            vol[f][i][q] += z
            vol[f][j][q] -= z
    count = sum(sum(z != 0 for z in row) for group in vol for row in group)
    if s in (GUARD, OTHER, "--+"):
        # Never use these uncorrected fields as volume-preserving upper trials.
        print("M", s, "uncorrected center. Nonzero flux coefficients", count)
    else:
        assert count == 0
        print("M", s, "exact seam, reflection, translation and 64 x 1323 flux checks passed")
