"""Fit upward M2 phasors from Matviichuk, King, Watson & Bos (2021).
DOI 10.25959/c2ky-ke60, CC BY 4.0. New estimates, not the authors' fits.
dainuofei with OpenAI Codex (GPT-6). CC BY 4.0. See README.md.
"""

import argparse
import csv
import hashlib
import re
import tarfile
from pathlib import Path

import numpy as np

ARCHIVE = {
    "jpl_gps_ar": "9ff18c41bb9fc018ba886de11b54c1ece750bea8562b3661f626147dedea3ebe",
    "esa_gpsglo": "662b6809a4d00a92b12da0cb4233387b6fb3ac8b7de362d5d47e1222415d1010",
    "cod_gpsglo": "c78fcdc9d70957b63608060d36b40f2e1d9e6c7c6082ca2d0905a689fb90093a",
}
DEFAULT = Path(__file__).with_name("stations.csv")
VARIANTS = ("full", "omit1", "omit2", "omit3", "omit4", "omit5", "simple", "carrier")
HEADER = ["station", "epochs"] + [
    f"{v}_{product}_{part}_mm"
    for v in VARIANTS
    for product in ("JPL", "ESA", "CODE")
    for part in ("real", "imag")
]
TIMES = np.arange(
    "2015-01-01T00:00",
    "2020-06-01T00:01",
    np.timedelta64(30, "m"),
    dtype="datetime64[m]",
)
N = len(TIMES) - 1  # omit the single right endpoint if present


def read_stations(path=DEFAULT):
    with path.open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == HEADER
        rows = list(reader)
    ids = np.array([a[0] for a in rows])
    counts = np.array([int(a[1]) for a in rows])
    values = np.array([a[2:] for a in rows], float).reshape(
        len(ids), len(VARIANTS), 3, 2
    )
    assert len(set(ids)) == len(ids) == 360 and np.all(np.isfinite(values))
    return ids, counts, values[..., 0] + 1j * values[..., 1]


def stream(folder, product, lookup):
    src = folder / f"au_{product}.tar.gz"
    with src.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != ARCHIVE[product]:
            raise ValueError(f"unexpected archive {src}")
    # No files are extracted. All three data archives use the same site order.
    with tarfile.open(src, "r|gz") as tar:
        for member in tar:
            if not member.isfile():
                continue
            station = Path(member.name).stem
            assert re.fullmatch(r"[A-Z0-9]{4}", station) and member.size < 20_000_000
            raw = tar.extractfile(member).read().splitlines()
            assert raw.pop(0) == b"TIME,E (mm),N (mm),U (mm)"
            idx = np.fromiter((lookup[x[:20]] for x in raw), int)
            assert np.all(np.diff(idx) > 0)
            vals = b" ".join(line.rsplit(b",", 1)[1] or b"nan" for line in raw)
            u = np.full(len(TIMES), np.nan)
            u[idx] = np.fromstring(vals, sep=" ")
            yield station, u[:N]


def design(n=N, modulate=True):
    """Time in UTC-like days. M2 carrier and three small satellite terms.
    See conditional.md for the Doodson phase convention and approximations.
    """
    d = np.arange(n) / 48
    t = (5478.5 + d + (67.184 + (d >= 181) + (d >= 731)) / 86400) / 36525
    elong = 297.8501954694 + 445267.1114469445 * t - 0.0017696111 * t * t
    node = 125.04455501 - 1934.1362619722 * t + 0.0020756111 * t * t
    F = 93.27209062 + 483202.0174577222 * t - 0.003542 * t * t
    L = 134.96340251 + 477198.8675605 * t + 0.0088553333 * t * t
    per = F + node - L
    m2 = np.exp(2j * np.deg2rad(360 * d - elong))
    if modulate:
        e = np.exp(1j * np.deg2rad(node))
        m2 *= (
            1
            + (
                -0.023589 * e
                + 0.000329 * e**2
                + 0.000366 * np.exp(2j * np.deg2rad(per))
            )
            / 0.632208
        )
    # Nuisance frequencies, cycles per day. The first eight define the reduced fit.
    freqs = [
        2.0,
        1.89598197,
        2.00547582,
        1.00273791,
        0.92953571,
        0.99726209,
        0.89324405,
        1.0,
        1.99726209,
        1.86454723,
        1.90083887,
        1.85969032,
        1.96856526,
        1.93227362 * 2,
        1.93227362 * 3,
        1.93227362 + 2.0,
        0.07320220,
        0.03629165,
        1 / 365.25,
        2 / 365.25,
        1.93227362 + 1 / 365.25,
        1.93227362 - 1 / 365.25,
    ]
    x = 2 * np.pi * d[:, None] * np.array(freqs)
    return np.column_stack(
        (m2.real, -m2.imag, np.ones(n), d / 1000, np.cos(x), np.sin(x))
    )


def phasor(g, y):
    a = np.linalg.solve(g, y)
    return a[0] + 1j * a[1]


def fit_site(u, designs, groups):
    x, carrier = designs
    ok = np.isfinite(u).all(axis=1)
    sums = []
    for idx in groups:
        idx = idx[ok[idx]]
        a = x[idx]
        sums.append((a.T @ a, a.T @ u[idx]))
    g = sum(p for p, _ in sums)
    y = sum(q for _, q in sums)
    z = [phasor(g, y)] + [phasor(g - p, y - q) for p, q in sums]
    short = np.r_[:12, 26:34]
    z.append(phasor(g[np.ix_(short, short)], y[short]))
    # Reuse the original normal equations except for the first two columns.
    b = carrier[ok, :2]
    g2 = g.copy()
    g2[:2, :] = b.T @ carrier[ok]
    g2[:, :2] = g2[:2, :].T
    y2 = y.copy()
    y2[:2] = b.T @ u[ok]
    z.append(phasor(g2, y2))
    return ok.sum(), np.asarray(z), np.sqrt(np.linalg.cond(g))


def estimate(folder):
    lookup = {
        str(t).replace("T", " ").encode() + b":00,": i for i, t in enumerate(TIMES)
    }
    designs = design(), design(modulate=False)
    groups = np.array_split(np.arange(N), 5)
    streams = [stream(folder, p, lookup) for p in ARCHIVE]
    result = {}
    for sites in zip(*streams, strict=True):
        ids, series = zip(*sites)
        assert len(set(ids)) == 1 and ids[0] not in result
        result[ids[0]] = fit_site(np.column_stack(series), designs, groups)
    assert len(result) == 360
    ids = np.array(sorted(result))
    counts, z, cond = zip(*(result[s] for s in ids))
    print(f"max site design condition number = {max(cond):.6f}")
    return ids, np.array(counts), np.stack(z)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "folder", type=Path, help="directory with the three UTas archives"
    )
    parser.add_argument(
        "--write", type=Path, help="create a new CSV instead of comparing"
    )
    args = parser.parse_args()
    ids, n, z = estimate(args.folder)
    if args.write:
        with args.write.open("x", encoding="ascii", newline="") as f:
            out = csv.writer(f, lineterminator="\n")
            out.writerow(HEADER)
            for station, k, v in zip(ids, n, z, strict=True):
                pairs = np.stack((v.real, v.imag), axis=-1)
                out.writerow([station, k] + [f"{q:.12f}" for q in pairs.ravel()])
    else:
        ids0, n0, z0 = read_stations()
        np.testing.assert_array_equal(ids, ids0)
        np.testing.assert_array_equal(n, n0)
        np.testing.assert_allclose(z, z0, atol=1e-8, rtol=0)
        print(
            f"{len(ids)} sites match; maximum phasor difference {np.max(abs(z - z0)):.3g} mm"
        )


if __name__ == "__main__":
    main()
