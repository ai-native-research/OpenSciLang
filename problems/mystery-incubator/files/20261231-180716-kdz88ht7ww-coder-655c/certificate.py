"""Exact closed interval relaxation of the Tsai field heading test (degrees)."""
import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import sys
DATA = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("data")
GROUPS = {"Ground_WindBlock": "MA2 MA30 MS274",
          "Ground_open": "MA69 MA79 MA80 MS253 MS254"}


TARGETS = set(" ".join(GROUPS.values()).split())


def read(path, column, method=None):
    with (DATA / path).open(encoding="utf-8-sig", newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["ID"] in TARGETS
                and r["Treatment"].endswith(" field")
                and (method is None or r["method"] == method)]
    result = {r["ID"]: F(r[column]) for r in rows}
    if len(result) != len(rows):
        raise ValueError("duplicate field ID in " + path)
    return result


def intersect(box, bands):
    # Closed bounds on x, y, x-y. Every intermediate box retains all three.
    (a,b),(c,d),(e,f) = out = tuple((max(l,u), min(h,v))
                                    for (l,h),(u,v) in zip(box,bands))
    if a <= b and c <= d and max(e,a-d) <= min(f,b-c):
        return out


def branches(g, w, error):
    # Relative to balloon, corrected rays must straddle 0 on a closed
    # arc of length <=180. At antipodes accept either entire semicircle.
    # Relax each pairwise difference independently by twice the error.
    r = 2*error
    for sign in (-1,1):
        lo, hi = sorted((0,180*sign))
        for i,j in product((-2,-1,0,1), repeat=2):
            a,b = g+360*i, w+360*j
            yield ((lo-r-a, hi+r-a), (-hi-r-b, -lo+r-b),
                   (lo-r-a+b, hi+r-a+b))


def check():
    balloon = read("v3/Fig1.csv", "Direction", "Balloon")
    winds = {"1": read("v1/Sup2.csv", "Wind_direction", "Balloon"),
             "3": read("v3/Sup2.csv", "Average WindDirection")}
    for method, names in GROUPS.items():
        ground = read("v3/Fig1.csv", "Direction", method)
        ids = names.split()
        print(method, names)
        for error in (5,7):
            survivors = []
            for versions in product("13", repeat=len(ids)):
                boxes = [((-180,180), (-180,180), (-360,360))]
                for k,v in zip(ids,versions):
                    g = (ground[k]-balloon[k]) % 360
                    w = (winds[v][k]+180-balloon[k]) % 360
                    boxes = [p for bands in branches(g,w,error) for box in boxes
                             if (p := intersect(box,bands))]
                if boxes:
                    survivors.append("".join(versions))
            print(f"+/-{error}: {len(survivors)}/{2**len(ids)} survive", *survivors)


if __name__ == "__main__":
    check()
