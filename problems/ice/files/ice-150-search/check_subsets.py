"""Alternate count starting at the saved coordinates, without importing project code.

Read membership.csv for the candidate set and parent edges. NumPy and SciPy
for a floating-point XYZ diagnostic only. Event count uses Python integers.
dainuofei with OpenAI Codex (GPT-6). CC BY 4.0.
"""

import csv
from collections import defaultdict
from itertools import product
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import cdist, pdist
from scipy.special import sph_harm_y

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
DIR = DATA / "subsets"
MODELS = ("tip4p", "tip4p-2005", "tip4p-ice")
BITS = 34
X = 1 << BITS  # greater than 2**33, the total number of choices


def read(p):
    with p.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def energy(ohh, model):
    """Project from oxygen and unit O-H directions, sum all intermolecular pairs."""
    o = ohh[:, 0]
    u, v = (unit(ohh[:, i] - o) for i in (1, 2))
    bis, across = unit(u + v), unit(u - v)
    theta = np.deg2rad(104.52 / 2)
    mid = o + 0.9572 * np.cos(theta) * bis
    span = 0.9572 * np.sin(theta) * across
    r6 = pdist(o, "sqeuclidean") ** -3
    if model == 0:
        q, d = 0.52, 0.15
        lj = (2510400 * r6 - 2552.24) * r6
    else:
        q, d, eps, sig = [None, (0.5564, 0.1546, 93.2, 3.1589), (0.5897, 0.1577, 106.1, 3.1668)][
            model
        ]
        s = r6 * sig**6
        lj = (4 * 0.00831446262 * eps) * s * (s - 1)
    sites = (mid + span, mid - span, o + d * bis)
    # Both orientations for unlike charges at distinct site indices.
    charge = 0.0
    for i, p in enumerate(sites):
        w = (1, 1, -2)[i]
        charge += w * w * (1 / pdist(p)).sum()
        for j in range(i):
            distances = cdist(p, sites[j])
            np.fill_diagonal(distances, np.inf)
            charge += w * (1, 1, -2)[j] * (1 / distances).sum()
    return lj.sum() + 1389.3526 * q * q * charge


def largest(o, strict):
    d = cdist(o, o)
    np.fill_diagonal(d, np.inf)
    near = d < 3.5
    if not strict:
        np.put_along_axis(near, d.argsort(axis=1)[:, 4:], False, axis=1)
    a, b = near.nonzero()
    x, y, z = unit(o[b] - o[a]).T
    angles = np.arccos(np.clip(z, -1, 1))
    modes = sph_harm_y(3, np.arange(-3, 4)[:, None], angles, np.arctan2(y, x))
    proj = np.zeros((len(o), 7), dtype=complex)
    np.add.at(proj, a, modes.T)
    den = np.linalg.norm(proj, axis=1)
    assert np.all(den > 1e-6)
    proj /= den[:, None]
    corr = (proj[a] * proj[b].conj()).sum(axis=1).real
    staggered = np.bincount(a[corr <= -0.8], minlength=len(o))
    eclipsed = np.bincount(a[(-0.35 <= corr) & (corr <= 0.25)], minlength=len(o))
    ice = (near.sum(axis=1) == 4) & ((staggered == 4) | ((staggered == 3) & (eclipsed == 1)))
    if not ice.any():
        return 0
    graph = (near | near.T)[np.ix_(ice, ice)]
    _, labels = connected_components(graph, directed=False)
    return int(np.bincount(labels).max())


def load():
    results = [{} for _ in MODELS]
    folders = ("", "extra", "late", "audit", "recent", "branches/gains", "branches/follow/gains")
    worst = 0.0
    with ZipFile(HERE / "coordinates.zip") as z:
        for i, folder in enumerate(folders):
            p = DATA / folder / "frames.xyz"
            if i < 4:
                info = z.getinfo(p.relative_to(HERE).as_posix())
                assert info.file_size < 6000000
                text = z.read(info).decode("utf-8")
            else:
                text = p.read_text(encoding="utf-8")
            lines = text.splitlines()
            rows = read(p.with_name("energies.csv"))
            assert len(lines) == 452 * len(rows)
            for j, row in enumerate(rows):
                block = lines[j * 452 : (j + 1) * 452]
                meta = dict(x.split("=", 1) for x in block[1].split() if "=" in x)
                name = meta["source"]
                k = MODELS.index(meta["model"])
                assert row["source"] == name and row["model"] == "TVI"[k]
                if name == "Z0":
                    continue
                assert name not in results[k] and block[0] == "450"
                assert [s.split()[0] for s in block[2:]] == list("OHH") * 150
                xyz = np.array([s.split()[1:4] for s in block[2:]], float).reshape(150, 3, 3)
                val = energy(xyz, k)
                sizes = [largest(xyz[:, 0], strict) for strict in (False, True)]
                err = abs(val - float(row["E"]))
                assert err < 5.2e-8 and sizes == [int(row["core"]), int(row["all4"])], (
                    name,
                    k,
                    val,
                    sizes,
                )
                worst = max(worst, err)
                results[k][name] = (float(val), *sizes)
    assert all(len(r) == 143 and r.keys() == results[0].keys() for r in results)
    print(
        "verified 429 energies, 858 largest groups. Largest absolute difference", worst, flush=True
    )
    return results


def evaluate(data, parents):
    """Sum by three first-ranked survivors. Encode size polynomials in base X."""
    children = defaultdict(list)
    ids = {s: 1 << i for i, s in enumerate(parents)}
    for s, t in parents.items():
        children[t].append(s)
    assert children[""] == ["E1i"] and len(ids) == 33
    down = {}

    def below(s):
        down[s] = ids[s] + sum(below(t) for t in children[s])
        return down[s]

    assert below("E1i") == 2**33 - 1

    def polynomial(yes, no):
        if yes & no:
            return 0, 0
        free = X ** yes.bit_count() * (1 + X) ** (33 - (yes | no).bit_count())

        def visit(s):
            # Excluding this row excludes the entire subtree.
            omit = int(not (down[s] & yes))
            if ids[s] & no:
                return omit
            keep = X
            for t in children[s]:
                keep *= visit(t)
            return omit + keep

        return free, visit("E1i")

    expected = {
        (r["choice"], r["field"], int(r["threshold"]), r["signs_TVI"]): (
            int(r["subsets"]),
            int(r["min_kept"]),
        )
        for r in read(DIR / "signs.csv")
    }
    observed = {}
    for field, cut in product(("core", "all4"), (10, 15, 20, 22)):
        index = 1 if field == "core" else 2
        events = []
        for dataset in data:
            # Require the first surviving optional row, and forbid its predecessors.
            # A fixed row ends the list. Opposite labels must be strictly separated.
            order = sorted(dataset, key=lambda s: dataset[s][0])
            ice = {s for s, r in dataset.items() if r[index] >= cut}
            assert dataset.keys() - parents.keys() - ice
            # None means ice is already present in the 110 mandatory candidates.
            missing = None if ice - parents.keys() else sum(ids[s] for s in ice)
            ways = []
            reject = 0
            for i, s in enumerate(order):
                assert all(
                    dataset[t][0] - dataset[s][0] > 2e-7
                    for t in order[i + 1 :]
                    if (t in ice) != (s in ice)
                )
                ways.append((ids.get(s, 0), reject, "-" if s in ice else "+", missing))
                if s not in ids:
                    break
                reject |= ids[s]
            events.append(ways)
        totals = defaultdict(int)
        for triple in product(*events):
            (a, b, c) = triple
            yes = a[0] | b[0] | c[0]
            no = a[1] | b[1] | c[1]
            if yes & no:
                continue
            # Inclusion-exclusion on absent ice. For the positive sign,
            # count all, then subtract those with no ice left.
            terms = []
            for _, _, symbol, missing in triple:
                col = [(symbol, 1, 0)]
                if symbol == "+" and missing is not None:
                    col.extend([("+", -1, missing), ("?", 1, missing)])
                terms.append(col)
            for x, y, z in product(*terms):
                sign = x[0] + y[0] + z[0]
                factor = x[1] * y[1] * z[1]
                pair = polynomial(yes, no | x[2] | y[2] | z[2])
                for policy, value in zip(("free", "linked"), pair):
                    totals[policy, sign] += factor * value
        for (policy, sign), value in totals.items():
            if not value:
                continue
            assert 0 < value < X**34
            counts = [(value >> (BITS * j)) % (1 << BITS) for j in range(34)]
            observed[policy, field, cut, sign] = (
                sum(counts),
                next(j for j, c in enumerate(counts) if c),
            )
    assert observed == expected
    print("verified", len(observed), "nonempty sign patterns with counts and minimum sizes")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("retain assertions")
    evaluate(load(), {r["source"]: r["parent"] for r in read(DIR / "membership.csv")})
