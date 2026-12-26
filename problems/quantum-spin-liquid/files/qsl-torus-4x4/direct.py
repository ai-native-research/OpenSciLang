"""Optional independent 65,536-component ground-state check (floating point).
Run with Python, NumPy and SciPy. This script imports none of the verifier.
dainuofei, CC BY 4.0.
"""

import csv
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

if not __debug__:
    raise RuntimeError("Assertions are part of the checks. Run without -O.")

N = 16
DIM = 2**N
SHAPE = (2,) * N
PAIRS = list(combinations(range(N), 2))


def make_edges(torus):
    E, J = [], []
    for y in range(4):
        for x in range(4):
            i, r, t = x + 4 * y, (x + 1) % 4, (y + 1) % 4
            if x < 3 or torus:
                E.append((i, r + 4 * y))
            if y < 3 or torus:
                E.append((i, x + 4 * t))
            if torus or (x < 3 and y < 3):
                J.extend([(i, r + 4 * t), (r + 4 * y, x + 4 * t)])
    assert len({tuple(sorted(b)) for b in E + J}) == len(E) + len(J)
    return E, J


def direct(E, J, g):
    # Axis zero is now the most significant bit. No magnetisation restriction.
    def action(v):
        x = v.reshape(SHAPE)
        out = np.zeros_like(x)
        tmp = np.zeros_like(x)
        for i, j in E:
            out += x.swapaxes(i, j)
        if g:
            for i, j in J:
                tmp += x.swapaxes(i, j)
            out += g * tmp
        return 0.5 * out.ravel() - 0.25 * (len(E) + g * len(J)) * v.ravel()

    H = LinearOperator((DIM, DIM), matvec=action, dtype=float)
    v0 = np.random.default_rng(927).standard_normal(DIM)
    e, x = eigsh(H, k=1, which="SA", tol=0, v0=v0)
    v = x[:, 0] / np.linalg.norm(x[:, 0])
    z = action(v)
    energy = np.dot(v, z)
    residual = np.linalg.norm(z - energy * v)
    assert residual < 1.0e-11 and abs(energy - e[0]) < 1.0e-11
    return energy, residual, v


def read_tables():
    d = Path(__file__).resolve().parent

    def rows(name):
        with (d / name).open(encoding="utf-8") as fp:
            return list(csv.DictReader(fp))

    return rows("summary.csv"), rows("pairs.csv"), rows("dimers.csv")


def check(torus, g, data):
    E, J = make_edges(torus)
    e, res, v = direct(E, J, g)
    x = v.reshape(SHAPE)
    images = np.stack([x.swapaxes(i, j).ravel() for i, j in PAIRS])
    images *= 0.5
    images -= 0.25 * v
    C = images @ v
    images -= C[:, None] * v
    D = images @ images.T
    assert abs(12 + 2 * sum(C)) < 1.0e-10
    if torus:
        ids = np.arange(N).reshape(4, 4)
        for axis in [0, 1]:
            translated = x.transpose(np.roll(ids, 1, axis=axis).ravel()).ravel()
            assert np.linalg.norm(translated - v) < 1.0e-10
    signs = np.array([(-1) ** (i + j + i // 4 + j // 4) for i, j in PAIRS])
    S = 0.75 + signs @ C / 8
    bc = "P" if torus else "O"
    tag = bc + format(g, ".2f")
    print(tag, len(E), "+", len(J), f"E = {e:.12f} S(pi,pi) = {S:.12f} residual {res:.2e}")
    summary, pairs, dimers = data
    (row,) = [r for r in summary if r["bc"] + r["g"] == tag]
    idx = {b: i for i, b in enumerate(PAIRS)}
    cs = [abs(C[idx[int(r["i"]), int(r["j"])]] - float(r[tag])) for r in pairs if r["i"] != r["j"]]
    ds, raw = [], []
    for r in dimers:
        a = idx[int(r["i"]), int(r["j"])]
        b = idx[int(r["k"]), int(r["l"])]
        ds.append(abs(D[a, b] - float(r[tag + "_D"])))
        raw.append(abs(D[a, b] + C[a] * C[b] - float(r[tag + "_raw"])))
    assert len(cs) == 120 and len(ds) == 7260
    err = [abs(e - float(row["E0"])), abs(S - float(row["Spp"])), max(cs), max(ds), max(raw)]
    print("abs difference E S C D raw", " ".join(f"{y:.2e}" for y in err))
    assert max(err) < 1.0e-10
    if torus and g == 0:
        bad, _, _ = direct(E + [(0, 1)], J, g)
        print(f"duplicate (0,1) {bad:.12f}")
        assert abs(bad + 11.643907246815316) < 1.0e-10


if __name__ == "__main__":
    data = read_tables()
    for periodic in [True, False]:
        for coupling in [0.0, 0.50, 0.55]:
            check(periodic, coupling, data)
