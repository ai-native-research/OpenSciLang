"""Internal cross-check for kelvin-x-split. Read-only, no project imports.
Construct all 960 ordered chart copies on the 64-cell torus and solve
incidence equations on individual side values, not on chamber potentials.
Input conventions as in Jeong v2 §§2.1, B.1, and the trial field JSON.
Usage: python -B audit_torus.py INPUT
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import json
import sys
from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path

if not __debug__:
    raise RuntimeError("Do not suppress assertions")
X = Path(__file__).resolve().parent
if len(sys.argv) != 2:
    raise SystemExit("Provide the input data root as the only argument")
source = Path(sys.argv[1])
PIN = {
    "goal": (
        source / "research_v2/goal_b/goal_b_coercivity_cert.json",
        "1a70abe424ed1fc6c62d67a3ddcd033a5ab9e1552e4cf2f7859cec071e2584bc",
    ),
    "trial": (
        X / "fields.json",
        "77a0d39dac7bacc75f266d97e55eae8ffe05f1985d56d50948393d082ae590f1",
    ),
}


@lru_cache(None)
def raw(key):
    path, digest = PIN[key]
    buf = path.read_bytes()
    assert sha256(buf).hexdigest() == digest
    return json.loads(buf, parse_float=Q)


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
Xphase = (1, 0, 0)


def sign(bits):
    return 1 - 2 * (sum(bits) % 2)


def shift(pt, h):
    return tuple((x + 200 * y) % 400 for x, y in zip(pt, h))


def motion(p=idp, s=ones, h=zero, translate=True):
    odd = sum(i > j for i, j in combinations(p, 2)) % 2
    off = 100 * odd * int(translate)
    return lambda pt: tuple((s[j] * pt[i] + off + 200 * h[j]) % 400 for j, i in enumerate(p))


def mod422(p):
    return p[0], p[1] % 200, p[2] % 200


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
    assert norm == {
        tuple(map(tuple, k)): (f, *sorted(ab)) for k, (f, ab) in raw("goal")["patches"]
    }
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


def sector(t, s):
    char = rt(s) + tuple(1 - 2 * q for q in t)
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
            for a, h in zip(acts, char):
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
    prows = [[(j, 1), (i, -v)] for perm, v in zip(volops, char) for i, j in enumerate(perm)]
    if not any(t):
        prows.append([(i, 1) for i in range(64)])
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
    # rank on the surviving patches, after excluding the constant at Gamma
    assert eliminate([list(w.items()) for *_, w in blocks], range(p))[1] == 0
    ncr = 1160 * len(blocks) + 20 * r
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
                probe(reps[k], cp if z == "a" else (lambda a: a))
                for (k, _), z in zip(ray, labels)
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
    assert faces == {
        "48": 384,
        "8": 128,
        "12": 192,
        "24": 192,
        "seam1": 192,
        "seam2": 192,
        "seam3": 192,
    }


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
    print(
        "Whole faces and side valences",
        sorted(nf.items()),
        sorted(Counter(len(v) for v in occ.values()).items()),
    )
    op = motion((0, 2, 1))
    pairs0 = [action(k, op) for k in ordered]
    for k, (u, a) in zip(ordered, pairs0):
        v, b = action(u, op)
        assert (v, a * b) == action(k, motion(h=ones))
    for i, g in enumerate(mirrors):
        j = (0, 2, 1)[i]
        for v in centers:
            assert op(g(v)) == shift(mirrors[j](op(v)), units[j])
    wrong = motion((0, 2, 1), translate=False)
    assert all(facekey(k, wrong) not in charts for k in ordered)
    print("R^2 and conjugacy verified. Omit half translation: missing charts", len(ordered))
    print(
        "Rank on 64 chambers",
        64 - eliminate([[(a, 1), (b, -1)] for _, a, b in charts.values()], range(64))[1],
    )
    assert eliminate([[(a, 1), (b, -1)] for _, a, b in charts.values()], range(64))[1] == 1
    print("Columns: t, sector, allowed patches, trace rank/segment, p, CR")
    for t in [Xphase, (1, 1, 0), ones, zero]:
        p = n = 0
        for letters in product("+-", repeat=3):
            s = "".join(letters)
            blocks, r, a, b, pp = sector(t, s)
            print("".join(map(str, t)), s, len(blocks), r, a, b)
            p += a
            n += b
            if t == Xphase:
                expected = {
                    "+++": (13, 38, 3),
                    "++-": (15, 39, 1),
                    "+-+": (15, 37, 0),
                    "+--": (17, 34, 0),
                }
                mirror = "+" + (s[1:] if s[0] == "+" else s[:0:-1])
                assert (len(blocks), r, a) == expected[mirror]
            if t == Xphase and s == "++-":
                v = [pp[i].get(0, 0) for i in range(16)]
                if v[6] < 0:
                    v = [-x for x in v]
                assert v == [0] * 6 + [1, -1] + [0] * 6 + [-1, 1]
        assert (p, n) == (7 + int(any(t)), 145120)
    spaces = Counter()
    # Subgroups of (Z/2)^3 on the torus, generated by at most three vectors.
    subs = {
        frozenset(
            tuple(sum(m[j] * g[j][i] for j in range(3)) % 2 for i in range(3)) for m in shifts
        )
        for g in product(shifts, repeat=3)
    }
    for sub in subs:
        allowed = [t for t in shifts if all(sign(a * b for a, b in zip(t, h)) == 1 for h in sub)]
        assert len(allowed) * len(sub) == 8
        spaces[len(allowed), sum(sum(t) == 1 for t in allowed)] += 1
    assert len(subs) == 16 and spaces == {
        (1, 0): 1,
        (2, 0): 4,
        (2, 1): 3,
        (4, 0): 1,
        (4, 1): 3,
        (4, 2): 3,
        (8, 3): 1,
    }
    print("Allowed phases and q histogram", sorted(spaces.items()))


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


@lru_cache(None)
def trial(s):
    """Lift the 16-cell representatives onto all 960 charts by orbit propagation."""
    tab = {tuple(map(tuple, k)): row for k, row in raw("trial")[s]}
    full = {}
    todo = deque()
    for k, (f, a, b) in charts.items():
        key = facekey(k, mod422)
        if key in tab:
            row = tab[key]
            assert len(row) == 441 and all(type(x) is int for x in row) and a % 16 != b % 16
            full[k] = row if a % 16 < b % 16 else [-v for v in row]
            todo.append(k)
    assert len(full) == 4 * len(tab) == 72
    vals = rt(s) + (-1, 1, 1)
    while todo:
        k = todo.popleft()
        for g, z in zip(acts, vals):
            j, st = g[k]
            w = full[k] if z * st > 0 else [-v for v in full[k]]
            if j in full:
                assert full[j] == w
            else:
                full[j] = w
                todo.append(j)
    assert len(full) == 960 and not seam_errors(full)
    return full


def check_trial():
    for s in ["++-", "+-+"]:
        v = trial(s)
        op = motion((0, 2, 1))
        g = push(v, op)
        assert not seam_errors(g)
        assert push(g, op) == {k: [-z for z in row] for k, row in v.items()}
        assert all(
            push(g, a) == {k: [p * z for z in row] for k, row in g.items()}
            for a, p in zip(gens, (-1, *rt(s)[:0:-1], -1, 1, 1))
        )
        assert seam_errors(push(v, op, False)) == (11616 if s == "++-" else 11576)
        print(
            s,
            "fourfold extension to 64, 0 seam/triple errors, omit orientation in R:",
            seam_errors(push(v, op, False)),
        )
        # No chamber weights in the computation below. Check symbolically
        # that every column has the same one-dimensional support, or is zero.
        p = [
            (int(i % 8 == 6) - int(i % 8 == 7)) * sign([i // 8]) * int(s == "++-")
            for i in range(64)
        ]
        w = {k: [p[a] - p[b]] * 441 for k, (_, a, b) in charts.items()}
        assert seam_errors(w) == 0
        for fld in (v, w):
            cells = [[[0] * 441 for i in range(64)] for j in range(3)]
            for k, (f, a, b) in charts.items():
                for j, x in enumerate(fld[k]):
                    cells[f][a][j] += x
                    cells[f][b][j] -= x
            for mat in cells:
                assert all(
                    all(y == p[i] * z for y, z in zip(row, mat[6])) for i, row in enumerate(mat)
                )


if __name__ == "__main__":
    check_maps()
    check_group()
    check_trial()
    print("PASS: 64 cells, 960 ordered patches, two lifted trial fields")
