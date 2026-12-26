"""Integer certificates for a bound on the number of low states.
No floating-point result is trusted in deciding positivity.
dainuofei, CC BY 4.0.
"""

from fractions import Fraction as F
from math import isqrt

import numpy as np
from scipy.linalg import cholesky

SCALE = 2**25
# Scalar coefficients of h,j,S^2,I are each floored to an integer.
BUDGET = 256 * (96 + 96 + 192 + 1)


def balance(block):
    q = np.array([isqrt(256 // int(d)) for d in block.d], dtype=np.int64)
    assert np.all((128 <= q * q * block.d) & (q * q * block.d <= 256))
    return q


def propose(a):
    assert np.isfinite(a).all() and np.max(abs(a)) <= 2**30
    return np.rint(a).astype(np.int64)


def rank_term(block, vectors):
    """The same columns must be used at both ends of each interval."""
    if not vectors:
        return None
    data = np.column_stack(vectors)
    assert data.shape == (block.n, len(vectors))
    return propose((SCALE * np.sqrt(8.0) / 16) * ((balance(block) * block.d)[:, None] * data))


def gram(A):
    # Bound every partial dot product via Cauchy-Schwarz, before multiplying.
    assert A.dtype == np.int64 and max(A.shape) <= 1700
    assert -(2**30) <= A.min() and A.max() <= 2**30
    big = np.abs(A) // 256 + 1
    assert np.max((big * big).sum(axis=1)) <= 2**43
    return A @ A.T


def positive(block, a, b, t, Z=None, c=0, pad=2.0**-11):
    """Prove positivity after adding ZZ^T to a scaled congruence of H-tI.

    H = a H1 + b H2 + c S^2. Return integer surplus; refusal is inconclusive.
    """
    a, b, t, c = map(F, (a, b, t, c))
    assert 0 <= a <= 1 and 0 <= b <= 1 and abs(t) <= 16 and abs(c) <= F(1, 2)
    assert block.n <= 1700
    k = SCALE**2 // 256
    i, j, s, tau = (int(x * k // 1) for x in (a / 4, b / 4, c, t))
    A = block.h * i + block.j * j
    if s:
        A += s * block.spin
    diag = np.diag_indices(block.n)
    A[diag] -= tau
    q = balance(block)
    A *= (block.d * q)[:, None]
    A *= q[None, :]
    if Z is not None:
        assert Z.shape[0] == block.n
        A += gram(Z)
    assert np.array_equal(A, A.T)

    # Only propose a Gram factor. The following inequalities are all integer.
    M = A.astype(float)
    M[diag] -= pad * SCALE**2
    L = propose(np.tril(cholesky(M, lower=True, check_finite=False)))
    D = A - gram(L)
    assert -(2**51) < D.min() and D.max() < 2**51
    slack = int(np.min(2 * D.diagonal() - np.abs(D).sum(axis=1))) - BUDGET
    assert slack > 0, (block.label, a, b, t, slack)
    return slack
