"""python halves.py DATA   (DATA contains v3/, or is v3/ itself)"""
import csv, sys
from fractions import Fraction
from math import cos, radians, factorial
from pathlib import Path

root = Path(sys.argv[1])
if (root / "v3").is_dir():
    root /= "v3"

def read(file, column):
    with (root / file).open(encoding="utf-8-sig", newline="") as f:
        rows = [(r["ID"], float(r[column])) for r in csv.DictReader(f)
                if r["Treatment"] == "Autumn field" and r.get("method", "Balloon") == "Balloon"]
    if len(rows) != 20 or len(dict(rows)) != 20:
        raise ValueError("Expected 20 distinct IDs in " + file)
    return dict(rows)

h = read("Fig1.csv", "Direction")
w = read("Sup2.csv", "Average WindDirection")
if h.keys() != w.keys():
    raise ValueError("ID mismatch")

def gap(i, j):
    return abs((h[i] - w[j] + 180) % 360 - 180)

def exact(ids):
    # Count bijections with every gap > 90 degrees by occupied wind slots.
    masks = [sum(1 << k for k, j in enumerate(ids) if gap(i, j) > 90) for i in ids]
    counts = {0: 1}
    for mask in sorted(masks, key=lambda m: bin(m).count("1")):
        nxt = {}
        for used, count in counts.items():
            free = mask & ~used
            while free:
                new = used | (free & -free)
                nxt[new] = nxt.get(new, 0) + count
                free &= free - 1
        counts = nxt
    n = sum(counts.values())
    d = factorial(len(ids))
    print(len(ids), n, "/", d, "=", Fraction(n, d))
    return Fraction(n, d)

gaps = [gap(i, i) for i in h]
hits = sum(g > 90 for g in gaps)
print("hits", hits, "min/max degrees", min(gaps), max(gaps))
a, b = [[i for i in h if (cos(radians(w[i])) > 0) == sign] for sign in (True, False)]
p = exact(a) * exact(b)
print("constrained", p, float(p))
q = exact(list(h))
print("unrestricted", q, float(q))
if (hits, len(a), len(b), p, q) != (20, 12, 8, Fraction(483,880), Fraction(269,55426800)):
    raise SystemExit("Mismatch")

