"""Audit Tsai field bearings by ID. Add --fig4 for the autumn sensitivity run."""
import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from fetch import SHA256, verified

ERRORS = (0, 5, 10, 15, 20)
OPEN, BLOCK = "Ground_open", "Ground_WindBlock"


def field(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            if row["Treatment"] in ("Summer field", "Autumn field"):
                yield (row["ID"], row["Treatment"]), row


def index(rows):
    rows = list(rows)
    result = dict(rows)
    assert len(rows) == len(result) == len({k[0] for k in result}) == 38
    assert Counter(k[1] for k in result) == {"Summer field": 18, "Autumn field": 20}
    return result


def distance(a, b):
    return abs((a - b + 180) % 360 - 180)


def maximum(offsets):
    # A rotation passes exactly the offsets in an open semicircle.
    # Slide its left edge up to just before the first included point.
    return max(sum((x - first) % 360 < 180 for x in offsets) for first in offsets)


def tolerance(g, b, opposite):
    """Least common error for the closed arc relaxation.

    At antipodality both semicircles count. This over-relaxes vector addition:
    equal opposing contributions sum to zero and have no direction.
    """
    def required(start, end):
        # Lift the start to zero. Adjusted centers must obey X <= Y <= Z <= X+180.
        # Each ordered pair's gap must enter [0,180]. Half the largest
        # deficit suffices: take X=max(-e,y-e-180,z-e-180), Y=max(X,y-e),
        # Z=max(Y,z-e). Zero or -360 covers all relevant lifts for e <= 90.
        for i, j in product((0, -360), repeat=2):
            y = (b - start) % 360 + i
            z = (end - start) % 360 + j
            yield max(0, -y, -z, y-z, y-180, z-180, z-y-180)
    return F(min(*required(g, opposite), *required(opposite, g)), 2)


def audit(root, fig4=False):
    for name in SHA256:
        if fig4 or name != "v3/Fig4.csv":
            verified(name, (root / name).read_bytes())
    fig = list(field(root / "v3/Fig1.csv"))
    balloon = index((k, F(r["Direction"])) for k, r in fig if r["method"] == "Balloon")
    strength = {k: r["Strength"] for k, r in fig if r["method"] == "Balloon"}
    ground = defaultdict(list)
    for k, r in fig:
        if k in balloon and r["method"] != "Balloon":
            ground[k].append((r["method"], F(r["Direction"]), r["Strength"]))
    assert len(ground) == 21
    assert {k[0]: len(v) for k, v in ground.items() if len(v) > 1} == {"MS226": 2}

    for case in (["v1", "v3", "printed"] if fig4 else ["v1", "v3"]):
        version = "v1" if case == "v1" else "v3"
        column = "Wind_direction" if version == "v1" else "Average WindDirection"
        rows = index(field(root / version / "Sup2.csv"))
        assert rows.keys() == balloon.keys()
        if version == "v1":
            assert all(r["method"] == "Balloon" and F(r["Butterfly_Direction"]) == balloon[k]
                       for k, r in rows.items())
        wind = {k: F(r[column]) for k, r in rows.items()}
        headings = balloon.copy()
        if case == "printed":
            entries = list(field(root / "v3/Fig4.csv"))
            printed = dict(entries)
            assert len(entries) == len(printed) == 20
            assert printed.keys() == {k for k in balloon if k[1] == "Autumn field"}
            for k, r in entries:
                assert r["method"] == "Balloon" and F(r["Wind_direction"]) == wind[k]
                headings[k] = F(r["Butterfly_Direction"])
            changed = {k for k in balloon if headings[k] != balloon[k]}
            print("Fig4 changes:", len(changed), "paired:", sorted(k[0] for k in changed & ground.keys()))
        passes = [k for k, b in headings.items() if distance(b, wind[k]) > 90]
        print(case, "balloon >90 from wind:", len(passes), "/ 38",
              dict(Counter(k[1] for k in passes)))
        print("ID season apparatus ground balloon wind opposite ground_pass on_arc min_error Fig1_ground_strength Fig1_balloon_strength")
        groups = defaultdict(list)
        for k, values in sorted(ground.items()):
            b, w = headings[k], wind[k]
            o = (w + 180) % 360
            for choice, (device, g, gs) in enumerate(values):
                e = tolerance(g, b, o)
                # A strict vector mixture can reach an endpoint, stay on
                # the original arc, or flip the arc strictly past 180.
                gap = distance(g, o)
                near = min(distance(g, b), distance(b, o))
                outside = distance(g, b) + distance(b, o) > gap
                assert gap < 180
                assert all((e > t) == (outside and near > 2*t and gap + 2*t <= 180)
                           for t in ERRORS)
                print(k[0], k[1].split()[0], device, *(float(x) for x in (g, b, w, o)),
                      int(distance(g, w) > 90), int(e == 0), float(e), gs,
                      strength[k] if headings[k] == balloon[k] else "NA")
                for n in ([choice] if len(values) == 2 else [0, 1]):
                    groups[n, device].append((o-g, e))
        print("MS226_choice apparatus N ground_pass max_rotated on_arc violations_at", *ERRORS)
        for n in (0, 1):
            a, d = groups[n, OPEN], groups[n, BLOCK]
            assert (len(a), len(d)) == (6, 15)
            for label, pairs in ((OPEN, a), (BLOCK, d), ("pooled", a+d)):
                offsets, errors = zip(*pairs)
                print(n+1, label, len(pairs), sum(distance(x, 0) < 90 for x in offsets),
                      maximum(offsets), errors.count(0),
                      *(sum(e > t for e in errors) for t in ERRORS))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=Path(__file__).with_name("data"))
    parser.add_argument("--fig4", action="store_true", help="append v3 Fig4 autumn headings")
    args = parser.parse_args()
    audit(args.directory, args.fig4)
