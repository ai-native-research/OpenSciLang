#!/usr/bin/env python3
"""Re-evaluate every search endpoint with the Ewald energy (ewald.py), group them, polish group
representatives with the Ewald energy, and compute reference close-packed stackings.

usage: python analyse.py N runs/n6_*.csv      -> prints summary, writes groupsN.csv and bestN_*.json
       python analyse.py stackings            -> relaxed energies of all close-packed stackings with <= 6 layers
"""
import sys, json, math, itertools, csv
from fractions import Fraction
import numpy as np
from scipy.optimize import minimize
from ewald import best
from six import unpack, pack, reduce_cell, antipodal_profile

HCP = -8.611070459371386   # lj-four reference value, for differences only


def ewald_obj(x, n):
    L, f = unpack(x, n)
    if abs(np.linalg.det(L)) < 0.1 * n:
        return 1e6
    return best(L, f)[0]


def polish(L, f, n, rounds=3):
    L, f = reduce_cell(L, f)
    x = pack(L, f)
    for _ in range(rounds):
        res = minimize(ewald_obj, x, args=(n,), method="L-BFGS-B",
                       options={"maxiter": 400, "gtol": 1e-9, "ftol": 1e-16, "eps": 1e-7})
        x = res.x
        L, f = reduce_cell(*unpack(x, n))
        x = pack(L, f)
    E, s = best(*unpack(x, n))
    return x, E, s


def write_json(path, x, n):
    L, f = unpack(x, n)
    E, s = best(L, f)
    L = L * s
    fr = lambda v: str(Fraction(float(v)).limit_denominator(10 ** 12))
    data = {"cell": [[fr(v) for v in row] for row in L], "atoms": [[fr(v % 1.0) for v in a] for a in f]}
    open(path, "w").write(json.dumps(data) + "\n")


def stacking(signs):
    m = len(signs)
    a1, a2 = np.array([1.0, 0, 0]), np.array([0.5, math.sqrt(3) / 2, 0])
    b = (a1 + a2) / 3
    h = math.sqrt(2 / 3)
    shift = np.cumsum([0] + list(signs[:-1]))
    pos = np.array([k * b + i * h * np.array([0, 0, 1.0]) for i, k in enumerate(shift)])
    a3 = sum(signs) * b + m * h * np.array([0, 0, 1.0])
    L = np.array([a1, a2, a3])
    f = pos @ np.linalg.inv(L)
    return L, f


def canonical(signs):
    """Representative of the class under cyclic shift, reversal and global sign change."""
    m = len(signs)
    cands = []
    for s in (signs, tuple(-v for v in signs)):
        for t in (s, s[::-1]):
            for k in range(m):
                cands.append(t[k:] + t[:k])
    return min(cands)


def stackings():
    seen = {}
    for m in range(1, 7):
        for signs in itertools.product((1, -1), repeat=m):
            c = canonical(signs)
            # skip sequences that are repetitions of a shorter period
            if any(m % p == 0 and c == c[:p] * (m // p) for p in range(1, m)):
                continue
            if c in seen:
                continue
            L, f = stacking(c)
            E0, _ = best(L, f)
            x, E, s = polish(L, f, m)
            hfrac = sum(1 for i in range(m) if c[i] != c[(i + 1) % m]) / m
            seen[c] = (E0, E)
            print(f"m={m} signs={''.join('+' if v > 0 else '-' for v in c)} h-fraction={hfrac:.3f} "
                  f"ideal={E0:.10f} relaxed={E:.12f} relaxed-HCP={E - HCP:+.3e}")
            sys.stdout.flush()


def endpoints(n, files):
    rows = []
    for fn in files:
        with open(fn) as fh:
            rd = csv.DictReader(fh)
            for r in rd:
                x = np.array([float(r[k]) for k in ["L00", "L10", "L11", "L20", "L21", "L22"] + [f"f{k}{c}" for k in range(1, n) for c in "xyz"]])
                L, f = unpack(x, n)
                E, s = best(L, f)
                anti = tuple(sorted(int(v) for v in r["anti"].split("/")))
                cn = tuple(sorted(int(v) for v in r["cn"].split("/")))
                rows.append(dict(seed=int(r["seed"]), family=int(r["family"]), E8=float(r["E_rc8"]), E=E, x=x, anti=anti, cn=cn))
    rows.sort(key=lambda r: r["E"])
    print(f"N={n}: {len(rows)} endpoints")
    groups = {}
    for r in rows:
        key = (r["cn"], r["anti"], round(r["E"], 5))
        groups.setdefault(key, []).append(r)
    out = []
    for key, rs in sorted(groups.items(), key=lambda kv: kv[1][0]["E"]):
        out.append((key, rs))
    with open(f"groups{n}.csv", "w") as fh:
        fh.write("rank,count,families,cn,anti,E_unpolished_min,E_polished,polished_minus_HCP,seed\n")
        for i, (key, rs) in enumerate(out):
            rep = rs[0]
            if i < 12 or len(rs) >= 20:
                x, Ep, s = polish(*unpack(rep["x"], n), n)
                write_json(f"best{n}_{i:02d}.json", x, n)
                pol = f"{Ep:.12f}"
                diff = f"{Ep - HCP:+.3e}"
            else:
                pol, diff = "", ""
            fam = "/".join(str(sum(1 for r in rs if r["family"] == k)) for k in range(3))
            fh.write(f"{i},{len(rs)},{fam},{'/'.join(map(str, key[0]))},{'/'.join(map(str, key[1]))},{rep['E']:.12f},{pol},{diff},{rep['seed']}\n")
            if i < 25:
                print(f"#{i}: count={len(rs)} fam={fam} cn={key[0]} anti={key[1]} E={rep['E']:.10f} polished={pol} ({diff}) seed={rep['seed']}")
    print(f"{len(out)} groups; lowest unpolished Ewald energy {rows[0]['E']:.12f} (seed {rows[0]['seed']}), minus HCP {rows[0]['E'] - HCP:+.3e}")
    nclose = sum(1 for r in rows if all(c == 12 for c in r["cn"]))
    print(f"endpoints with all coordination numbers 12: {nclose}")


if __name__ == "__main__":
    if sys.argv[1] == "stackings":
        stackings()
    else:
        endpoints(int(sys.argv[1]), sys.argv[2:])
