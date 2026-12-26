"""Check published symmetry dimensions alone. No Hamiltonian. dainuofei, OpenAI Codex (GPT-6), CC BY 4.0."""

from collections import Counter
from itertools import product
from math import comb, gcd, lcm


def divide(n, d):
    q, r = divmod(n, d)
    if r:
        raise ValueError(f"nonintegral dimension {n}/{d}")
    return q


def translations(a, b):
    """Half filling, k=0, even under spin inversion on Z_a x Z_b."""
    size = a * b
    total = 0
    for x, y in product(range(a), range(b)):
        order = lcm(a // gcd(a, x), b // gcd(b, y))
        cycles = size // order
        if cycles % 2 == 0:
            total += comb(cycles, cycles // 2)
        if order % 2 == 0:
            total += 2**cycles
    return divide(total, 2 * size)


def fixed(permutation):
    """Return tr(P), tr(P F) at half filling and the parity of the site permutation."""
    n = len(permutation)
    if set(permutation) != set(range(n)):
        raise ValueError("permutation expected")
    coefficients = [1] + [0] * (n // 2)
    alternating = sign = 1
    seen = set()
    for i in range(n):
        if i in seen:
            continue
        length = 0
        while i not in seen:
            seen.add(i)
            length += 1
            i = permutation[i]
        for j in range(n // 2, length - 1, -1):
            coefficients[j] += coefficients[j - length]
        alternating *= 0 if length % 2 else 2
        if length % 2 == 0:
            sign *= -1
    return coefficients[-1], alternating, sign


def stripes(L):
    """Sparse coefficients of the spin state X-Y; orientation interchange negates it."""
    state = {}
    for axis, coeff in [(0, 1), (1, -1)]:
        for start in (0, 1):
            up = frozenset(
                x * L + y for x, y in product(range(L), repeat=2) if (x, y)[axis] % 2 == start
            )
            state[up] = coeff
    if len(state) != 4 or any(
        len(s) * 2 != L * L or state.get(frozenset(range(L * L)) - s) != c
        for s, c in state.items()
    ):
        raise ValueError("stripe filling or spin flip")
    return state


def square(L):
    """Compute the k=0 even dimension and its C4v A1/B1 subspaces separately."""
    total = identity = b1 = axes = a1_odd_flip = 0
    test = stripes(L)
    for swap, u, v in product((0, 1), (-1, 1), (-1, 1)):
        for dx, dy in product(range(L), repeat=2):
            perm = []
            for x, y in product(range(L), repeat=2):
                a, b = (y, x) if swap else (x, y)
                perm.append((u * a + dx) % L * L + (v * b + dy) % L)
            ordinary, flipped, sign = fixed(perm)
            trace = ordinary + flipped
            a1_odd_flip += ordinary - flipped
            # All translations and axial reflections are even for L=4 and 6.
            if sign != (-1 if L == 6 and swap else 1):
                raise ValueError("fermion reordering sign")
            for occupied, c in test.items():
                moved = frozenset(perm[i] for i in occupied)
                if test.get(moved) != (-c if swap else c):
                    raise ValueError("stripe B1 character")
            total += trace
            b1 += (-1 if swap else 1) * trace  # character of x^2 - y^2
            if not swap:
                axes += trace
            if (swap, u, v) == (0, 1, 1):
                identity += trace
    return (
        divide(identity, 2 * L * L),
        divide(axes, 8 * L * L),
        divide(total, 16 * L * L),
        divide(b1, 16 * L * L),
        divide(a1_odd_flip, 16 * L * L),
    )


def verify():
    # Period lattices with basis (a,0), (t,b), 0 <= t < a, ab = 36.
    counts = Counter(gcd(a, t, 36 // a) for a in range(1, 37) if 36 % a == 0 for t in range(a))
    if counts != {1: 72, 2: 12, 3: 6, 6: 1}:
        raise ValueError("period lattice enumeration")
    print("36 sites, number of period lattices by first Smith invariant:", dict(counts))
    alternatives = {d: translations(d, 36 // d) for d in sorted(counts)}
    if [d for d in alternatives if alternatives[d] == 126056625] != [6]:
        raise ValueError("Wei Appendix C dimension mismatch")
    print("36 sites (d, 36/d), k=0, flip+: ", alternatives)
    for L, published in [(4, 107), (6, 15804956)]:
        k0, axes, a1, b1, odd = square(L)
        if axes != a1 + b1:
            raise ValueError("double-axis-even space must split under coordinate exchange")
        if a1 != published or k0 != translations(L, L):
            raise ValueError(f"S Table I or translation trace mismatch for L={L}")
        if L == 6 and (odd != 15761166 or a1 + odd != 31566122):
            raise ValueError("A1 before resolving spin flip")
        print(
            f"L={L}: A1 before resolving spin flip {a1 + odd}, flip- {odd}, "
            f"tested {8 * L * L} site permutations (parity, stripe B1)"
        )
        print(
            f"L={L}: k=0, flip+ {k0}, both axes + {axes}, A1 {a1} (S Table I), B1 {b1} (derived)"
        )


if __name__ == "__main__":
    verify()
