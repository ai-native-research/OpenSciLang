"""Exact consistency intervals for the questionable coupling, without spectra.
Public sample only. dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

from itertools import combinations, pairwise

from audit import F, read, require, show

LOW = F(-3, 4)
HIGH = F(1, 2)


def compress(data):
    # At a repeated coupling only the largest lower and smallest upper
    # bounds matter. Keep centres unexpanded until the comparison.
    ys = {}
    for x, y in data:
        ys.setdefault(x, []).append(y)
    return [(x, max(v), min(v)) for x, v in sorted(ys.items())]


def margins(nodes, eps):
    """Nonnegative iff concavity and both slope bounds allow all the boxes."""
    for _, lo, hi in nodes:
        yield hi - lo + 2 * eps
    for (x, a, b), (y, c, d) in combinations(nodes, 2):
        yield b + HIGH * (y - x) - c + 2 * eps
        yield d - LOW * (y - x) - a + 2 * eps
    for (x, a, _), (y, _, b), (z, c, _) in combinations(nodes, 3):
        yield (z - x) * (b + 2 * eps) - (z - y) * a - (y - x) * c


def required(data):
    """Smallest common vertical half-width, including repeated abscissae."""
    v = compress(data)
    w, active = max((a - b, (x,)) for x, a, b in v)
    for (x, a, b), (y, c, d) in combinations(v, 2):
        w, active = max(
            (w, active), (c - b - HIGH * (y - x), (x, y)), (a - d + LOW * (y - x), (x, y))
        )
    for (x, a, _), (y, _, b), (z, c, _) in combinations(v, 3):
        w, active = max((w, active), (((z - y) * a + (y - x) * c) / (z - x) - b, (x, y, z)))
    require(min(margins(v, w / 2)) == 0, "half-width")
    return w / 2, active


def allowed(data, target, eps):
    """Intersect affine inequalities while the new abscissa stays in one gap."""
    nodes = compress(data)
    answer = []
    for i in range(1, len(nodes)):
        left, right = nodes[i - 1][0], nodes[i][0]
        lo, hi = left, right

        def at(x, i=i):
            return margins(nodes[:i] + [(x, target, target)] + nodes[i:], eps)

        for a, b in zip(at(left), at(right), strict=True):
            if max(a, b) < 0:
                break
            if min(a, b) < 0:
                cut = left - a * (right - left) / (b - a)
                if a < 0:
                    lo = max(lo, cut)
                else:
                    hi = min(hi, cut)
            if lo > hi:
                break
        else:
            if answer and answer[-1][1] == lo:
                lo = answer.pop()[0]
            answer.append((lo, hi))
    return answer


def verify(data, y, eps, intervals):
    # Independently build the least admissible concave polygon at the endpoints,
    # midpoints and nearby exterior probes. Merge equal abscissae this time.
    def check(x, expected):
        nodes = compress(data + [(x, y)])
        points = []
        for u, _, top in nodes:
            v = max(lo - eps + min(LOW * (u - z), HIGH * (u - z)) for z, lo, _ in nodes)
            for (a, l, _), (b, r, _) in combinations(nodes, 2):
                if a < u < b:
                    v = max(v, ((b - u) * l + (u - a) * r) / (b - a) - eps)
            if v > top + eps:
                require(not expected, "missing admissible endpoint")
                return
            points.append((u, v))
        slopes = [(b - a) / (y - x) for (x, a), (y, b) in pairwise(points)]
        require(
            expected and [HIGH, *slopes, LOW] == sorted([HIGH, *slopes, LOW], reverse=True),
            "interpolant",
        )

    dx = F(1, 10**10)
    for a, b in intervals:
        for t in (a, b, (a + b) / 2):
            check(t, True)
        for t in (a - dx, b + dx):
            check(t, False)


def main():
    groups = read()
    data = [
        (F(g, 100), v.value)
        for (L, g), group in groups.items()
        if L == 6
        for v in group.values()
        if v.kind == "ED" and v.trace == "own" and v.row["bc"] == "P"
    ]
    target = groups[6, 60]["Mor/ED"].value
    require(len(data) == 38 and target == F("-.50381"), "inputs")
    eps = F(1, 100000)
    for remove in [(), (60,), (50, 60)]:
        anchors = [(x, y) for x, y in data if x * 100 not in remove]
        base, _ = required(anchors)
        need, ids = required(anchors + [(F(3, 5), target)])
        out = allowed(anchors, target, eps)
        print("omitted g*100", remove, "anchors", len(anchors), "minimum tolerance", show(base))
        print("with Mor ED at 0.60", show(need), "active g", *(show(t) for t in ids))
        for a, b in out:
            print("g", a, b, "~", show(a), show(b))
        verify(anchors, target, eps, out)
        require(
            len(out) == 2 and any(a <= F(1, 2) <= b for a, b in out) and need > eps > base,
            "two branches",
        )
        hits = [k for k in range(201) if any(a <= F(k, 100) <= b for a, b in out)]
        print("compatible hundredths", hits)
    print("PASS")


if __name__ == "__main__":
    main()
