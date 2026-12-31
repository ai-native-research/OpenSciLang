"""Sharp digitization bounds for Iiams et al. (2019), SI p. 11, Fig. S3A,B.
Python 3.8+ standard library. Default summary rounded to two decimals.
--csv gives exact fractions for all cutoffs and pooled AB.
>c excludes readings <= c. Excess9 keeps all females and scores max(x-9,0).
Optional --verify PDF checks the published raster before computing bounds.
Article https://doi.org/10.1073/pnas.1913915116
SI https://ftp.ebi.ac.uk/pub/databases/biostudies/S-EPMC/188/S-EPMC6911188/Files/pnas.1913915116.sapp.pdf
Outcome: mature oocytes per female. A = one backcross, B = three.
W and M are LP minus SP in wild-type siblings and ninaB1 -/- respectively.
I = W - M. R = M/W is signed. AB pools dots within each cell.
Independent integer choices describe uncertainty, not sampling variation.
"""
import argparse
import csv
import hashlib
import re
import sys
import zlib
from collections import Counter
from fractions import Fraction as F

SHA256 = "b688a18c4a67f7483a78c0b3cc7b6abe5ca3fc36fe32f0e3ea67b4f594f98914"
GROUPS = ("WT_LP", "WT_SP", "KO_LP", "KO_SP")
SIZE = {"A": (20, 15, 14, 9), "B": (19, 13, 21, 12)}
# Zero-based pixel centers, y down. Axis zero, upper tick y, upper label, tick x.
AXIS = {"A": (586.5, 83.5, 80, 110), "B": (1284.5, 785.5, 120, 107)}
DOTS = {
    ('A', 'WT_LP'): (
        (203, 511.5), (206, 486.5), (201, 453.5), (210, 441.5),
        (195, 437.5), (214, 427), (206, 408), (207, 400),
        (199, 389.5), (219, 377), (194, 368.5), (210, 359),
        (210, 310), (217.5, 274), (196, 271.5), (210.5, 226.5),
        (207, 195), (216, 189), (201, 165), (197, 107),
    ),
    ('A', 'WT_SP'): (
        (302.5, 590), (341, 589.5), (311.5, 589.5), (321, 589),
        (330, 589), (335.5, 589), (307, 588.5), (316, 588),
        (346, 588), (325, 588), (322.5, 578.5), (320, 517),
        (328, 511.5), (311, 509.5), (320, 475.5),
    ),
    ('A', 'KO_LP'): (
        (425, 510.5), (437.5, 500.5), (423, 481.5), (442, 442),
        (423.5, 431.5), (436, 428.5), (426.5, 373), (436, 368),
        (425, 358), (430, 321), (435.5, 236.5), (435, 178),
        (431, 144), (433, 106.5),
    ),
    ('A', 'KO_SP'): (
        (554, 588), (537, 586.5), (539, 498), (557, 475.5),
        (543.5, 460), (546.5, 385.5), (553, 350.5), (534, 322.5),
        (538.5, 240),
    ),
    ('B', 'WT_LP'): (
        (200.5, 1158.5), (208, 1148), (192, 1138), (203, 1114),
        (202, 1069), (213, 1038), (202, 1035.5), (189.5, 1035.5),
        (189.5, 1011), (212, 1006), (200, 1005.5), (217, 998.5),
        (204, 985), (195, 937), (213, 932), (210, 896),
        (189.5, 888.5), (199, 855), (199, 802),
    ),
    ('B', 'WT_SP'): (
        (304, 1284), (316, 1279), (303, 1272), (312.5, 1256.5),
        (303, 1229), (316, 1223.5), (305, 1216), (311, 1183),
        (301, 1168), (317, 1159.5), (309, 1092), (302, 1027.5),
        (306, 976.5),
    ),
    ('B', 'KO_LP'): (
        (426, 1218), (425, 1137.5), (423.5, 1120.5), (435.5, 1118),
        (417, 1113), (437, 1107.5), (424.5, 1098), (436, 1079.5),
        (419, 1072.5), (431, 1061.5), (421, 1047.5), (440, 1046.5),
        (419, 1028), (423.5, 1011), (432.5, 990), (417.5, 986),
        (431, 973), (418, 959.5), (426, 941.5), (422, 899.5),
        (425, 875.5),
    ),
    ('B', 'KO_SP'): (
        (538.5, 1168), (541, 1135.5), (532, 1135.5), (547, 1099.5),
        (530.5, 1097), (548, 1080.5), (536, 1077), (529.5, 1058.5),
        (544, 1056), (541.5, 1019), (535, 989), (540.5, 872.5),
    ),
}


def verify(pdf):
    """Specific to the pinned PDF. Object 68 is a Flate RGB image."""
    if hashlib.sha256(pdf).hexdigest() != SHA256:
        raise ValueError("SI PDF SHA-256 mismatch")
    start = re.search(rb"(?ms)^68 0 obj\n.*?\nstream\n", pdf).end()
    rgb = zlib.decompress(pdf[start:])
    if len(rgb) != 1836 * 1886 * 3:
        raise ValueError("Unexpected raster")

    def pixel(x, y):
        i = (1836 * y + x) * 3
        return rgb[i:i + 3]

    def centers(left, right, top, bottom, threshold):
        # Four-connected chromatic components, inclusive bounding-box midpoints.
        pending = set()
        for y in range(top, bottom):
            for x in range(left, right):
                color = pixel(x, y)
                if max(color) - min(color) > threshold:
                    pending.add((x, y))
        while pending:
            component = [pending.pop()]
            for x, y in component:
                for q in ((x-1, y), (x+1, y), (x, y-1), (x, y+1)):
                    if q in pending:
                        pending.remove(q)
                        component.append(q)
            yield tuple((min(v) + max(v)) / 2 for v in zip(*component))

    for p, (zero, top, _, tx) in AXIS.items():
        for tick in (top, zero):
            rows = [y for y in range(int(tick)-3, int(tick)+5)
                    if max(pixel(tx, y)) < 100]
            if rows != [int(tick), int(tick)+1]:
                raise ValueError((p, tick, rows))
        windows = [(188, 225), (299, 352), (413, 449), (526, 566)]
        for g, (left, right) in zip(GROUPS, windows):
            y0, y1 = (95, 600) if p == "A" else (795, 1295)
            if (p, g) == ("A", "WT_SP"):
                # Touching outlines at baseline. Separate by their cyan cores.
                found = list(centers(left, right, y0, 584, 15))
                found.extend(centers(left, right, 584, 596, 150))
            else:
                found = list(centers(left, right, y0, y1, 15))
            if Counter(found) != Counter(DOTS[p, g]):
                raise ValueError((p, g, found))
            print(p, g, len(found), "centers verified", file=sys.stderr)


def nearest(panel, y):
    zero, top, cap, _ = AXIS[panel]
    value = (F(zero) - F(y)) * cap / (F(zero) - F(top))
    return max(0, int((value + F(1, 2)) // 1))


def cell(values, radius, cutoff):
    """For each retained size keep the least and greatest attainable sum."""
    states = {0: (0, 0)}
    for n in values:
        updated = {}
        for size, (low, high) in states.items():
            for v in range(max(0, n-radius), n+radius+1):
                keep = v > cutoff
                k, add = size + int(keep), v if keep else 0
                lo, hi = low + add, high + add
                a, b = updated.get(k, (lo, hi))
                updated[k] = min(a, lo), max(b, hi)
        states = updated
    if 0 in states:
        raise ValueError("Possible empty cell")
    return (min(F(a, k) for k, (a, _) in states.items()),
            max(F(b, k) for k, (_, b) in states.items()),
            min(states), max(states))


def difference(a, b):
    return a[0] - b[1], a[1] - b[0]


def analyze(panel, radius, cutoff):
    cells = [cell([nearest(p, y) for p in panel for _, y in DOTS[p, g]],
                  radius, cutoff) for g in GROUPS]
    w = difference(*cells[:2])
    m = difference(*cells[2:])
    if w[0] <= 0:
        raise ValueError("Positive WT denominator required")
    corners = [a/b for a in m for b in w]
    return cells, (w, m, difference(w, m), (min(corners), max(corners)))


def excess9(panel, radius):
    """Monotone score, so cell extrema use all lower or all upper endpoints."""
    cells = []
    for g in GROUPS:
        ns = [nearest(p, y) for p in panel for _, y in DOTS[p, g]]
        lo, hi = (F(sum(max(n+d-9, 0) for n in ns), len(ns))
                  for d in (-radius, radius))
        cells.append((lo, hi, len(ns), len(ns)))
    w = difference(*cells[:2])
    m = difference(*cells[2:])
    return cells, (w, m, difference(w, m))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", metavar="PDF", help="check original SI PDF")
    parser.add_argument("--csv", action="store_true", help="exact detailed results")
    args = parser.parse_args()
    for p in SIZE:
        if tuple(len(DOTS[p, g]) for g in GROUPS) != SIZE[p]:
            raise ValueError("Printed sample sizes disagree")
    if args.verify:
        with open(args.verify, "rb") as source:
            verify(source.read())
    out = csv.writer(sys.stdout, lineterminator="\n")
    if args.csv:
        out.writerow(["panel", "radius", "rule"] +
                     [g + suffix for g in GROUPS for suffix in ("_nmin", "_nmax")] +
                     [v + suffix for v in "WMIR" for suffix in ("_min", "_max")])
    else:
        print("panel radius  I(all)       I(>5)        min I(>c)  c                  I(Excess9)")
    for panel in (("A", "B", "AB") if args.csv else ("A", "B")):
        for radius in (0, 1, 2):
            rows = {c: analyze(panel, radius, c) for c in range(-1, 10)}
            lower = [rows[c][1][2][0] for c in range(10)]
            worst = min(lower)
            ties = "/".join(str(c) for c, v in enumerate(lower) if v == worst)
            excess = excess9(panel, radius)
            if args.csv:
                for c, (cells, bounds) in rows.items():
                    out.writerow([panel, radius, "all" if c < 0 else f">{c}"] +
                                 [n for cell in cells for n in cell[2:]] +
                                 [v for pair in bounds for v in pair])
                out.writerow([panel, radius, "Excess9"] +
                             [n for cell in excess[0] for n in cell[2:]] +
                             [v for pair in excess[1] for v in pair] + ["", ""])
            else:
                def interval(row):
                    return "..".join(f"{float(v):.2f}" for v in row[1][2])
                print(f"{panel:5} {radius:3}     {interval(rows[-1]):13}"
                      f"{interval(rows[5]):13}{float(worst):7.2f}    {ties:18} "
                      f"{interval(excess)}")


if __name__ == "__main__":
    main()
