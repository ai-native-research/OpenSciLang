"""Integer trial fields on a doubled cell. CC BY 4.0, dainuofei / OpenAI Codex (GPT-6)."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from math import prod

from model import SCALE, SIGNS, boundary, v


def character(g, sig):
    return (-1) ** g[1] * prod(s for z, s in zip(g[0], sig) if z == -1)


def expand(topo, sig, samples):
    """Extend in the orientation from the smaller chamber index to the larger."""
    patches, _, _, perms, actions = topo
    whole = {}
    for k, data in samples.items():
        a, b = patches[k][1]
        assert len(data) == 441 and all(type(x) is int for x in data)
        for g, perm in perms.items():
            h = actions[k, g]
            sign = character(g, sig) * (1 if perm[a] < perm[b] else -1)
            y = [sign * t for t in data]
            assert whole.setdefault(h, y) == y
    assert whole.keys() == patches.keys()
    return whole


def seams(topo, lifted):
    """Every endpoint, in the common direction. Count failed scalar equations."""
    patches, links, fibers, _, _ = topo
    traces = defaultdict(list)
    for (k, q), (edge, rev) in links.items():
        _, (a, b) = patches[k]
        y = [lifted[k][boundary(q, i)] for i in range(21)]
        traces[edge].append(((a, b), y[::-1] if rev else y))
    seen = Counter()
    bad = 0
    for edge, values in traces.items():
        seen[len(values)] += 21
        if len(values) == 2:
            x, y = [z for ab, z in values]
            bad += sum(a != b for a, b in zip(x, y))
        else:
            a, b, c = fibers[edge]
            w = dict(values)
            bad += sum(i + j != k for i, j, k in zip(w[a, b], w[b, c], w[a, c]))
    assert seen == {2: 3024, 3: 4704}
    return bad


class Field:
    def __init__(self, source, sig, table):
        self.sig = sig
        topo = source.topo
        patches, links, _, perms, _ = topo
        self.space = n, tests, reps, _ = v.sector(topo, sig)
        assert (n, len(tests)) == ((18180, 1) if sig == SIGNS[0] else (18140, 0))
        self.u = {tuple(map(tuple, key)): vals for key, vals in table}
        assert len(reps) == len(table) == len(self.u) == 18
        assert self.u.keys() == {k for k, _ in reps}
        self.lift = expand(topo, sig, self.u)
        assert not seams(topo, self.lift)

        # Determine the actual pressure eigenspace also by a direct projection.
        p = [tests[0].get(i, 0) if tests else 0 for i in range(16)]
        for i in range(16):
            col = [
                sum(character(g, sig) for g, perm in perms.items() if perm[i] == j)
                for j in range(16)
            ]
            assert all(col[j] * sum(a * a for a in p) == 16 * p[i] * p[j] for j in range(16))
            if not tests:
                assert not any(col)
        self.w = {key: p[a] - p[b] for key, (_, (a, b)) in patches.items()}
        assert not seams(topo, {key: [w] * 441 for key, w in self.w.items()})
        assert self.w == {
            k: y[0]
            for k, y in expand(topo, sig, {key: [self.w[key]] * 441 for key, _ in reps}).items()
        }

        # Break one nonzero trace at one interior knot.
        k = next(k for k, q in links if self.lift[k][boundary(q, 10)] != 0)
        q = next(q for q in range(4) if self.lift[k][boundary(q, 10)] != 0)
        broken = dict(self.lift)
        broken[k] = broken[k].copy()
        broken[k][boundary(q, 10)] *= -1
        assert seams(topo, broken) == 1

        self.groups = [
            [(mult, self.u[k], self.w[k]) for k, mult in reps if patches[k][0] == f]
            for f in range(3)
        ]
        assert [sum(m for m, u, w in g) for g in self.groups] == [96, 96, 48]
        print("X", v.label(sig), "CR coordinates", n, "pressure", p)
        print("P1 lift: 240 charts, 3024 + 4704 knot tests, broken sign: 1 failure")

    def gram(self, f, a, b):
        return F(sum(m * t[a] * t[b] for m, t, w in self.groups[f]), SCALE**2)

    def linear(self, f, a):
        return F(sum(m * w * t[a] for m, t, w in self.groups[f]), SCALE)

    def square(self, f):
        return sum(m * w * w for m, t, w in self.groups[f])
