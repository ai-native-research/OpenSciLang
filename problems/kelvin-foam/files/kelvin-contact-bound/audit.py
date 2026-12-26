"""Integer audit for the two certificates in mixed.md. Python 3.9+.
Run python3 -IBS audit.py for a self-contained third cover.
Add --compare to also import bounds.py and cross.py next to this file,
match their binary subdivisions and check every final box by integers.
By dainuofei, OpenAI Codex (GPT-6), CC BY 4.0.
"""

import sys
from collections import Counter
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


def verify(ok, what):
    if not ok:
        raise ArithmeticError(what)


# One real unit is S ticks. The endpoints of all visited boxes are exact.
S = 10**16 * (1 << 38) * 69
S2, S3 = S**2, S**3
B = 1 << 42
GRID = S * B**2
verify(S % B == 0, "moment grid")


def exact(v):
    a = F(v) * S
    verify(a.denominator == 1, ("inexact endpoint", v))
    return a.numerator


def ceil(n, d):
    verify(d > 0, "positive divisor")
    return -((-n) // d)


def cubelow(n):
    # n>=0; independent root bisection, exact integer powers checked.
    lo, hi = 0, 1 << ((n.bit_length() + 2) // 3)
    while hi - lo > 1:
        j = (lo + hi) // 2
        if j * j * j <= n:
            lo = j
        else:
            hi = j
    verify(lo**3 <= n < (lo + 1) ** 3, "integer cube")
    return lo


def atan(n):
    lo = sum(F((-1) ** i, (2 * i + 1) * n ** (2 * i + 1)) for i in range(18))
    return lo, lo + F(1, 37 * n**37)


p5, p239 = atan(5), atan(239)
pi = exact("3.141592653589793")
verify(
    F(pi, S) < 16 * p5[0] - 4 * p239[1] < 16 * p5[1] - 4 * p239[0] < F("3.141592653589794"), "pi"
)
k, q, z, lam, mu, C, D = map(exact, (".9", "1.43", "5.1326", ".46", ".91", ".0747513", ".0012976"))
joint = F(".44") ** 2
phi0 = 1 + 3 * F(C, S) / (2 * F(".44")) + 2 * F(D, S) / joint
slope = F(C, S) / (2 * F(".44") ** 3) + F(D, S) / joint**2
verify(F(2 * S, 3 * mu) ** 3 < 1 - 3 * F(lam, S) ** 2 / 4, "cut volume derivative")
verify(F("4.83") ** 3 < 36 * F(pi, S) and F(".72") ** 2 * 6**3 < 36 * F(pi, S), "root")
verify(lam * mu % S == 0, "shallow depth")
shallow = lam * mu // S


def moment(upper_A, H):
    # At m=i/B the area variable is n/GRID where n=upper_A*i^2.
    base = phi0.numerator * S - H * phi0.denominator
    if base <= 0:
        return None
    cutoff = joint.numerator * GRID // joint.denominator
    line = (base * GRID * slope.denominator) // (S * phi0.denominator * slope.numerator)
    c2d, d0 = C * C * GRID, D * GRID

    def ok(i):
        n = upper_A * i * i
        if n <= cutoff:
            return n <= line
        lhs = (H - S) * n - d0
        return lhs <= 0 or lhs * lhs <= c2d * n

    low, high = 0, B + 1
    while high - low > 1:
        i = (low + high) // 2
        if ok(i):
            low = i
        else:
            high = i
    verify(ok(low), "phi witness")
    return low * (S // B)


def cap(c, m):
    return (4 * S**4 - 3 * c * c * S2 + c**3 * m) // (4 * S3)


def possible(x, y, l, r, dl, dr, delta, target=z):
    # All inputs in ticks, delta a direct upper bound on d-r.
    gamma = 36 * pi * S3 // y**3
    if r * r < gamma * S:
        return "curvature"
    X, Y = x // 138, ceil(y, 138)
    wlow, whigh = S - ceil(Y * dr, S), S - X * dl // S
    verify(0 < wlow <= whigh <= S and 0 < X <= Y < S // 10 and 0 <= delta <= S, "geometry range")
    top = S + ceil(2 * k * r * Y, S2) + ceil(k * k * Y * Y, S3) - q * (x - target) // x
    verify(top > 0, "H numerator")
    H = ceil(top * S2, wlow * wlow)
    A = ceil(y * whigh * whigh, S2)
    m = moment(A, H)
    if m is None:
        return None
    if m == S:
        return "moment"
    # T factored at (1-Y)^3. This form uses that for Y<1/10,
    # Y^2*(3-(1+l)*Y) is increasing, as is Y/(1-Y).
    numer = (S - Y) ** 3 * S2 - (S - l) * Y * Y * (3 * S2 - (S + l) * Y)
    tau = S2 * numer // (S2 - dl * Y) ** 3
    g = gamma * tau * tau // S2
    verify(0 < tau <= S and g > 0, "ratio")
    w, f = cap(lam, m), S - lam * m // S
    if g > S or g * w * S > f**3:
        return "volume"
    j = ceil(Y * delta, wlow)
    error = isqrt((r * r - gamma * S) * j * (2 * S + j)) // S + 1
    L = tau * (l - error) // S
    if L <= 0:
        return None
    if L > S:
        return "curvature"
    if L * L <= g * S:
        return None
    W = min(S, ceil(f**3, g * S))
    verify(0 < w <= W <= S and W >= 8413 * S // 10000, "volume bracket")
    alpha = (S * cubelow(W * W * cap(shallow, m)) - mu * W) // (S - mu)
    if alpha > S:
        return "area"
    if alpha <= 0 or 3 * alpha * (L * L - g * S) < g * S * (S - alpha):
        return None
    # Direct integer lower and upper bounds for the two sides of (22).
    left = (
        isqrt(L * L * (S + 2 * alpha) // (3 * S))
        - isqrt((L * L - g * S) * (S - alpha) // (3 * S))
        - 1
    )
    right = f + isqrt((S - L) * (f * f - isqrt(g * w * f * S)) // S) + 1
    if left > right:
        return "mixed"
    return None


def reduce_box(box, mode, target=z):
    x, y, l, r, a, b = box
    verify(0 < x <= y <= 6 * S and 0 <= l <= r <= S and 0 <= a <= b <= S, "box")
    if mode == "own":
        # Input l,r bound 1-r_original; a,b bound d-r_original.
        if a > r:
            return "triangle"
        u, v = max(l, a), r
        dl, dr = S - v + a, S - max(0, u - b)
        return possible(x, y, S - v, S - u, dl, dr, min(v, b), target)
    if mode == "beta":
        dl = S - ceil((S - l) * (S - a), S)
        dr = S - (S - r) * (S - b) // S
        return possible(x, y, l, r, dl, dr, ceil((S - l) * b, S), target)
    if l > b:
        return "triangle"
    return possible(x, y, l, min(r, b), max(l, a), b, b - l, target)


def control():
    x, r, p = map(exact, ("5.11", ".98", ".25"))
    d = r + (S - r) * p // S
    for mode, box in [
        ("beta", (x, x, r, r, p, p)),
        ("direct", (x, x, r, r, d, d)),
        ("own", (x, x, S - r, S - r, d - r, d - r)),
    ]:
        verify(reduce_box(box, mode) == "mixed", "positive control")
        verify(reduce_box(box, mode, exact("5.14")) is None, "harder point")
    print("positive and unresolved controls passed", flush=True)


SIZES = {"beta": (223913, 29), "direct": (172775, 30)}


def reference(mode):
    if mode == "beta":
        import bounds

        return lambda v: bounds.exclude(*(F(x, S) for x in v), F(z, S))
    import cross

    verify(cross.z == F(z, S), "same target")
    return lambda v: cross.verify(*(F(x, S) for x in v))


def cover(mode="own"):
    if mode == "own":
        start = ("4.83", "6", "0", ".28", "0", ".28")
        # Weighted split differs from both supplied proofs.
        weights = (11, 2, 1)
    else:
        start = ("4.83", "6", ".72", "1") + (("0", "1") if mode == "beta" else (".72", "1"))
        weights = (400, 80, 1) if mode == "beta" else (25, 5, 2)
        select = reference(mode)
    root = tuple(map(exact, start))
    stack = [(root, 0)]
    classes, hist = Counter(), Counter()
    total = 0
    while stack:
        box, depth = stack.pop()
        widths = [box[2 * i + 1] - box[2 * i] for i in range(3)]
        tag = reduce_box(box, "own") if mode == "own" else select(box)
        if tag:
            outcome = tag if mode == "own" else reduce_box(box, mode)
            verify(outcome is not None, ("not confirmed", mode, tag, [F(v, S) for v in box]))
            classes[tag, outcome] += 1
            hist[depth] += 1
            total += widths[0] * widths[1] * widths[2]
            continue
        verify(depth < 48, ("unresolved", mode, box))
        j = 2 * max(range(3), key=lambda i: widths[i] * weights[i])
        verify(box[j] < box[j + 1] and (box[j] + box[j + 1]) % 2 == 0, "exact split")
        mid = (box[j] + box[j + 1]) // 2
        stack.append((box[:j] + (mid,) + box[j + 1 :], depth + 1))
        stack.append((box[: j + 1] + (mid,) + box[j + 2 :], depth + 1))
    verify(total == (root[1] - root[0]) * (root[3] - root[2]) * (root[5] - root[4]), "volume")
    verify(sum(F(n, 2**d) for d, n in hist.items()) == 1, "tree mass")
    if mode != "own":
        verify((sum(hist.values()), max(hist)) == SIZES[mode], "original statistics")
    print(mode, "leaves, depth, volume", sum(hist.values()), max(hist), F(total, S3), flush=True)
    print("class pairs", dict(sorted(classes.items())), flush=True)


if __name__ == "__main__":
    verify(sys.argv[1:] in ([], ["--compare"]), "expected optional --compare")
    print("target", F(z, S), flush=True)
    control()
    cover()
    if len(sys.argv) > 1:
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        for mode in SIZES:
            cover(mode)
