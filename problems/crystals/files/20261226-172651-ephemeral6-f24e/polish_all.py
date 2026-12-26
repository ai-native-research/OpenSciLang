#!/usr/bin/env python3
"""Polish, with the Ewald energy, every endpoint that is not in a group of at least 20 members
(groups as in analyse.py: sorted coordination numbers, sorted antipodal counts, unpolished energy to 1e-5).
usage: python polish_all.py N runs/nN_*.csv  -> polishedN.csv"""
import sys, csv
from collections import Counter
import numpy as np
from multiprocessing import Pool
from ewald import best
from six import unpack
from analyse import polish, HCP


def load(n, files):
    rows = []
    for fn in files:
        for r in csv.DictReader(open(fn)):
            x = np.array([float(r[k]) for k in ["L00", "L10", "L11", "L20", "L21", "L22"] + [f"f{k}{c}" for k in range(1, n) for c in "xyz"]])
            cn = tuple(sorted(int(v) for v in r["cn"].split("/")))
            an = tuple(sorted(int(v) for v in r["anti"].split("/")))
            rows.append((int(r["seed"]), x, cn, an))
    return rows


def unpolished(args):
    n, x = args
    return best(*unpack(x, n))[0]


def polished(args):
    n, x = args
    try:
        return polish(*unpack(x, n), n)[1]
    except Exception:
        return float("nan")


if __name__ == "__main__":
    n = int(sys.argv[1])
    rows = load(n, sys.argv[2:])
    with Pool(18) as p:
        e0 = p.map(unpolished, [(n, r[1]) for r in rows])
    keys = [(r[2], r[3], round(e, 5)) for r, e in zip(rows, e0)]
    size = Counter(keys)
    todo = [i for i, k in enumerate(keys) if size[k] < 20]
    with Pool(18) as p:
        ep = p.map(polished, [(n, rows[i][1]) for i in todo])
    with open(f"polished{n}.csv", "w") as fh:
        fh.write("seed,cn,anti,E_unpolished,E_polished,polished_minus_HCP\n")
        for i, e in sorted(zip(todo, ep), key=lambda t: t[1]):
            r = rows[i]
            fh.write(f"{r[0]},{'/'.join(map(str, r[2]))},{'/'.join(map(str, r[3]))},{e0[i]:.12f},{e:.12f},{e - HCP:+.3e}\n")
    print(f"N={n}: {len(rows)} endpoints, {len(rows) - len(todo)} in groups of >= 20, polished {len(todo)}")
    print(f"lowest unpolished energy over all endpoints: {min(e0):.12f} ({min(e0) - HCP:+.3e} vs HCP)")
    good = [e for e in ep if e == e]
    print(f"lowest polished energy among the {len(todo)}: {min(good):.12f} ({min(good) - HCP:+.3e}); failures: {len(ep) - len(good)}")
