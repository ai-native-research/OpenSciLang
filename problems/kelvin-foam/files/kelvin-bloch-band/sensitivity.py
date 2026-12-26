"""Falsification test for one discarded Gamma reduction, not for Q itself.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
Developed from the internal review of this draft. The main theorem does not
use any of the finer C1.3 Hessian inputs tested here.
"""

import sys
from fractions import Fraction as F
from math import lcm
from pathlib import Path

import numpy as np
from bounds import gamma
from patch import BY_TYPE, UNIFORM, compress, local
from verify_band import prepare


def witness(K, n, count, goal):
    """Propose directions, then use arbitrary-size integers throughout."""
    A = {key: 32 * x for key, x in K.items()}
    den = lcm(*(x.denominator for x in A.values()))
    W = np.zeros((n, n), dtype=object)
    for (i, j), x in A.items():
        assert 0 <= j <= i < n and (x * den).denominator == 1
        W[i, j] = W[j, i] = int(x * den)
    vectors = np.linalg.eigh(np.array(W, dtype=float) / den)[1][:, :count]
    V = np.array(
        [[round(x * 2**30) for x in row] for row in vectors.tolist()], dtype=object
    )
    assert all(type(x) is int for x in V.flat)
    Z = V.T @ W @ V
    assert np.array_equal(Z, Z.T) and all(type(x) is int for x in Z.flat)
    m = min(
        -Z[i, i] - sum(abs(Z[i, j]) for j in range(count) if j != i)
        for i in range(count)
    )
    margin = F(m, den * 2**60)
    assert margin > F(goal) > 0
    print("  negative dimension >=", count, "scaled dominance", float(margin))


def main(root):
    args, mesh = prepare(root, by_type=True)
    lam, ph = F(".83"), F(".73")
    for a in (UNIFORM[0], BY_TYPE[0]):
        for b in (UNIFORM[1], BY_TYPE[1]):
            print("discarded alpha=.71 lambda=.83 ph=.73. Hessian bounds", a, b)
            data = local(
                *args, F(".71"), F(".46"), F(".025"), F(".12"), density=(a, b, F(0))
            )
            S = compress(data, lam, None)
            if a == UNIFORM[0]:
                K, n = mesh.gamma_matrix(S, 1, ph)
                assert n == 153
                witness(K, n, 8, ".05428" if b == UNIFORM[1] else ".04858")
            else:
                mesh.gamma(S, 1, ph, 0)
                gamma(mesh, data, lam, ph, F(".81058"), F("1.2"), F(".6"))
    print("PASS: the discarded reduction depends on the F1 input in these four tests")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: sensitivity.py ROOT")
    main(Path(sys.argv[1]))
