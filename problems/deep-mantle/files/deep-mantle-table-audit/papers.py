"""Offline PDF checks. dainuofei, CC BY 4.0. See README.md for inputs and limits."""
import argparse
import math
import re
import subprocess
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from xml.etree import ElementTree as ET

from layers import check, verified

RICH = "136d974ec3d3b8db7e2598480993467064cd948520fb037b946892ae222a251e"
SUPP = "d8de3d65f84d3032ee4dadcd26ea0a28cf7d94bc5e62f0150e319f7170625709"
KDR = "d40eef84fc86b38f064999ef59b36e24ac2b4f18c803df1154e2aae6f3eb1ec9"
KSUPP = "49de83984c19a92a862e21571af5ceb1863d64940db13d10563db48e8d46aaa6"
ROB = "c6127fcfd80a504e74ce89fcd8cf02a2e03d9c537b8a1ec337ac79a127a0644a"
# Digest of the visual transcription, not of PDF bytes or extracted text.
VISUAL = "195821175bd6ced34fc922bb56a723edd7eb8dfa04ac670c3a60e1146948bcc6"
MODELS = ("LLNL-G3D-JPS", "TX2011", "SEMUCB-WM1", "SAVANI", "S40RTS")
VISC = ("S10", "F10V1", "F10V2")


def poppler(name, path, page, *options):
    cmd = [name, "-f", str(page), "-l", str(page), *options, str(path)]
    if name != "pdftoppm":
        cmd.append("-")
    return subprocess.check_output(cmd)


def text(path, page):
    return poppler("pdftotext", path, page, "-layout").decode("utf-8")


def parse_table(raw, tag):
    # Supplement page 9 contains *both* tables S2 and S3.
    block = raw.partition(f"Table {tag}:")[2]
    width = {"S1": 10, "S3": 9, "S4": 9}[tag]
    cols = 1 if tag == "S4" else 2
    rows = [line.split() for line in block.splitlines()]
    rows = [r for r in rows if len(r) == width and r[0] in MODELS]
    keys = list(product(MODELS, VISC)) if cols == 2 else [(m,) for m in MODELS]
    check([tuple(r[:cols]) for r in rows] == keys, f"{tag}: row keys, count or order")
    if tag == "S3":
        normalized = "".join(" ".join(row) + "\n" for row in rows)
        check(sha256(normalized.encode("ascii")).hexdigest() == VISUAL,
              "S3: mismatch with transcription (including printed precision)")
    return {k: tuple(map(F, r[cols:])) for k, r in zip(keys, rows)}


def votes(data):
    result = []
    print("S3 (R dimensionless, C in %). Order LUM UMM LMM ULM LLM C_U C_L, tests L U both")
    for i, ((model, visc), row) in enumerate(data.items(), 1):
        u, b = row[-2:]
        bottom, upper = b >= F("0.8"), u <= F("0.2")
        result.append((bottom, upper, bottom and upper))
        numbers = [f"{float(v):.2f}" for v in row[:5]] + [f"{float(v):.1f}" for v in (u, b)]
        print(f"{i:02d} {model:12} {visc:5}", *numbers, " ", *map(int, result[-1]))
    tallies = tuple(map(sum, zip(*result)))
    check(tallies == (12, 13, 11), "threshold totals")
    print("L U both:", *tallies)
    lower = [x[-1] for x in data.values()]
    upper = [x[-2] for x in data.values()]
    counts = {0} | {sum(x >= y for x in lower) for y in set(lower)}
    check(13 not in counts and max(x for x in lower if x < F(".8"))+F(".05") < F(".8"),
          "possible alternate threshold")
    print("L>0.8, L>0.75, U<0.2:", sum(v > F(".8") for v in lower),
          sum(v > F(".75") for v in lower), sum(v < F(".2") for v in upper))
    print("all attainable lower counts for common lower cut:", sorted(counts))
    print("IQR (median of halves excluding the median), U L:",
          *[(float(sorted(v)[3]), float(sorted(v)[11])) for v in (upper, lower)])


def fig4(path, data):
    # Fixed coordinates from an independent inspection of the upright raster.
    raw = poppler("pdftoppm", path, 7, "-singlefile", "-scale-to", "3980")
    magic, size, depth, pix = raw.split(b"\n", 3)
    w, h = map(int, size.split())
    check(magic == b"P6" and depth == b"255" and (w, h) == (3006, 3980)
          and len(pix) == 3*w*h, "unexpected Fig. 4 geometry")

    def bluish(x, y, cut):
        k = 3*(y*w+x)
        red, _, blue = pix[k:k+3]
        return blue > 160 and blue-red > cut

    def estimate(x, y0, y100, cut):
        y = y0-7  # ignore the stroke at the origin
        if not bluish(x, y, cut):
            return 0
        while y > y100 and bluish(x, y-1, cut):
            y -= 1
        return 15*(y0-y)/(y0-y100)

    # First and last bin centres, y at 0 and 100%. The C axes run backwards.
    axes = [(425, 1018, 1275, 918), (1207, 1800, 1275, 918), (1990, 2582, 1275, 918),
            (1142, 1438, 2415, 2058), (2315, 2612, 2415, 2058),
            (1044, 398, 2415, 2058), (2218, 1572, 2415, 2058)]
    errors = []
    for j, (left, right, y0, y100) in enumerate(axes):
        n, step = (5, F(".1")) if j < 5 else (10, F(".2"))
        counts = Counter(r[j] for r in data.values())
        recovered = []
        for i in range(n+1):
            x = round(left + (right-left)*i/n)
            samples = [estimate(x+shift, y0, y100, cut)
                       for shift, cut in product((-9, 0, 9), (20, 27, 34))]
            recovered.append(round(sorted(samples)[4]))
            errors.extend(abs(q-counts[i*step]) for q in samples)
        check(sum(recovered) == 15, "Fig. 4 total")
        print("Fig. 4 column", j+3, "ascending bins:", *recovered)
    check(len(errors) == 52*9 and max(errors) < .5, "histogram discrepancy")
    print(f"Fig. 4: {len(errors)} readings, max error {max(errors):.4f} of one model")


def scale(data):
    # Human readings of chi_C in panels f and i of Fig. 2, then Figs. S1-S6.
    # A consistency test, not a fit to the underlying CMB observation.
    figures = [("TX2011", "S10", "2.1", "0.0"), ("TX2011", "F10V1", "1.7", "0.0"),
               ("TX2011", "F10V2", "2.5", "0.1"), ("LLNL-G3D-JPS", "S10", "0.1", "0.0"),
               ("SEMUCB-WM1", "S10", "0.7", "0.0"), ("S40RTS", "S10", "0.3", "0.1"),
               ("SAVANI", "S10", "0.1", "0.0")]
    a, b = F(".005"), F(".05")
    low, high = F(0), math.inf
    for m, v, heat, thermo in figures:
        for fig, table in zip((F(heat), F(thermo)), data[m, v][3::4]):
            low = max(low, (fig-b)/(table+a))
            if table > a:
                high = min(high, (fig+b)/(table-a))
    check((low, high) == (F(130, 33), F(510, 127)), "chi_C labels")
    print(f"Fig/table chi_C common factor compatible with rounding: [{low}, {high}]")
    bounds = []
    for key, (g, n, t, c, gg, nn, tt, cc) in data.items():
        check(max(abs(g-n-t-c), abs(gg-nn-tt-cc)) <= 4*a, "S1 sum")
        # Reweight printed winners, holding all candidates fixed. Linear in k.
        for k in (F(1), high):
            bounds.append((g-gg-2*a+(k-1)*(c-cc-2*a), key, k))
    floor, pair, k = min(bounds)
    check(floor == F(".03"), "S1 paired margin")
    print(f"Fixed-model lower bound on G_T-G_TC: {float(floor):.3f} at {pair}, k={k}")
    print("S1 minimum printed thermochemical score:", min((v[4], k) for k, v in data.items()))


def stoneley(data):
    changes = {m: tuple(100*(a-b)/a for a, b in zip(v[::2], v[1::2]))
               for (m,), v in data.items()}
    for m, values in changes.items():
        print("S4 % reductions (s=2, all, M, S)", m, *(f"{float(v):+.3f}" for v in values))
    check([m for m, v in changes.items() if v[0] > 0] == ["TX2011"]
          and sum(v[-1] > 0 for v in changes.values()) == 4, "S4 directions")
    a, b = data[("TX2011",)][:2]
    u = F(".0005")
    print("TX2011 s=2 reduction range from rounding (%):",
          *(f"{float(100*(1-(b+t)/(a-t))):.4f}" for t in (u, -u)))


def fig_s10(supplement, data):
    # Read 20 evenly spaced colour bins from the scale, not the colours of
    # the coefficient symbols. Only the interior bins are used for bounds.
    raw = poppler("pdftoppm", supplement, 14, "-singlefile", "-scale-to", "1850")
    magic, size, depth, image = raw.split(b"\n", 3)
    w, h = map(int, size.split())
    check((magic, depth, w, h) == (b"P6", b"255", 1309, 1850), "Fig. S10 geometry")

    def rgb(x, y):
        start = 3*(w*y+x)
        return image[start:start+3]

    def level(x, y):
        labels = []
        for dx, dy, shift in product((-15, 15), (13, 17), (-2, 0, 2)):
            pixel = rgb(x+dx, y+dy)
            matches = [(math.dist(pixel, rgb(320+12*i+shift, 1150)), i) for i in range(20)]
            (error, idx), (second, _) = sorted(matches)[:2]
            check(error < 5 and second > 10, "S10 colour ambiguity")
            labels.append(idx)
        check(len(set(labels)) == 1, "inconsistent S10 readings")
        return labels[0]

    width = F(".30") / 20
    thermal, thermo = [], []
    for j, model in enumerate(MODELS):
        for k, (x, group) in enumerate(((274, thermal), (714, thermo))):
            bins = [level(x+80*j, 355+80*t) for t in range(10)]
            check(bins[9]*width <= data[(model,)][k] <= (bins[9]+1)*width, "S4 vs S10 total")
            if model == "TX2011":
                check(min(bins) > 0 and max(bins) < 19, "possible clipping")
                check(sum(bins[:9])*width/9 <= data[(model,)][k] <=
                      (sum(bins[:9])/F(9)+1)*width, "S10 per-mode vs S4")
                group.extend(bins[:9])
    print("S10 TX2011 s=2 bins by mode (zero-based)", thermal, thermo)
    check(thermal[:2] == thermo[:2], "S10 two low modes")
    # Eq. 11 is an equal mean over modes. Multiply the rounding intervals
    # by 9 before comparing them with the sum from the last two individual-mode rows.
    a, b = data[("TX2011",)][:2]
    total = [9*(a-b+e*F(".001")) for e in (-1, 1)]
    gap = sum(thermal[-2:])-sum(thermo[-2:])
    pair = [(gap+2*e)*width for e in (-1, 1)]
    check(2*pair[0] > total[1] and pair[1] < total[0], "S10 pair dominance and remainder")
    print("S10 sum of improvements, all / 2S25+3S26:", tuple(map(float, total)), tuple(map(float, pair)))
    print("S10 pair fraction bounds:", pair[0]/total[1], pair[1]/total[0])
    print("S10 remaining seven mean bounds:", (total[0]-pair[1])/7, (total[1]-pair[0])/7)


def koelemeijer(main, supplement):
    # Poppler may give U+0002 instead of the minus glyph in this table.
    txt = text(verified(main, KDR), 6)
    lines = [s for s in txt.splitlines() if re.match(r"^\s*[2468]\s+", s) and s.count(" to ") == 3]
    expected = [
        "2 .9 1.3 .2 .4 -2 -1 .9 .2 -2 .57", "4 -1.7 2.3 .5 2.4 -9 0 1.9 1.8 0 .42",
        "6 -3.3 -1.2 .6 1.3 -10 -3 -2.2 1.1 -4 .48", "8 3.8 3.8 2 2 -3 -3 3.8 2 -3 .42"]
    check(len(lines) == len(expected), "KDR Table 1 rows")
    for line, target in zip(lines, expected):
        fields = re.sub(r"[\x02−-]\s*", "-", line.replace(" to ", " ")).split()
        check(list(map(F, fields)) == list(map(F, target.split())), f"KDR {target}")
    print("KDR Table 1: all four rows (ranges, optima, P) match")
    sup = text(verified(supplement, KSUPP), 17)
    # Exclude the one-layer depth sweep. For these rows -1 etc. are the
    # lowermost R_LL, not the R_LL of the overlying interval.
    trials = [s.split() for s in sup.splitlines() if re.match(r"\s*2[34]00km.+[12]00km\s", s)]
    check(len(trials) == 16, "KDR two-layer rows")
    expected_scores = (".86 .86 .86 .64", ".86 .86 .64 .86",
                       ".47 .44 .44 .47", ".49 .44 .42 .47")
    for i, scores in enumerate(expected_scores):
        group = trials[4*i:4*i+4]
        label = ("2S16" if i < 2 else "joint", ("100km", "200km")[i % 2])
        check(all(row[3] == label[1] for row in group), "KDR layer order")
        check([F(r[4]) for r in group] == [F(".3"), -1, -2, -4], "KDR basal scaling order")
        check([F(r[-2]) for r in group] == list(map(F, scores.split())), "KDR scores")
        print("KDR", *label, "scores", scores, "L2", *(r[-1] for r in group))


def read_medians(pdf, page, maximum, step, count):
    """Read vertical median strokes using x-axis ticks on a linear scale."""
    svg = ET.fromstring(poppler("pdftocairo", pdf, page, "-svg"))
    strokes = []
    for path in svg.iter("{http://www.w3.org/2000/svg}path"):
        p = path.get("d", "").split()
        transform = path.get("transform", "")
        if len(p) != 6 or p[0] != "M" or p[3] != "L" or not transform.startswith("matrix("):
            continue
        a, b, c, d, dx, dy = map(float, transform[7:-1].split(","))
        x, y, xx, yy = map(float, [p[1], p[2], p[4], p[5]])
        if abs(x-xx) < .01 and b == c == 0:
            strokes.append((dy+d*(y+yy)/2, dx+a*(x+xx)/2, abs(d*(yy-y))))
    ticks = sorted(x for y, x, length in strokes if 2.8 < length < 3)
    mids = sorted((y, x) for y, x, length in strokes if 14 < length < 18)
    check(len(ticks) == maximum//step + 1 and len(mids) == count, "SVG stroke count")

    def scale_x(x):
        return maximum*(x-ticks[0])/(ticks[-1]-ticks[0])

    check(max(abs(scale_x(x)-step*i) for i, x in enumerate(ticks)) < .01, "tick calibration")
    check(all(0 <= scale_x(x) <= maximum for _, x in mids), "axis bounds")
    return [scale_x(x) for _, x in mids]


def robson(path):
    pdf = verified(path, ROB)
    # HAL version has a cover. Table 3 (first column) and Fig. 6 are on page 8.
    raw = text(pdf, 8).split("Table 3.")[1]
    pairs = []
    for line in raw.splitlines():
        match = re.search(r"(\d+\.\d{2})\s+(\d+\.\d{2})\s*$", line[:79])
        if match:
            pairs.append(tuple(map(F, match.groups())))
    check(len(pairs) == 15, "Robson Table 3 fields")
    synthetic = read_medians(pdf, 8, 300, 50, 11)
    field = read_medians(pdf, 12, 200, 25, 4)
    # Fig. 10 orders SP12RTS before S20RTS, unlike the last two table rows.
    medians = synthetic + [field[0], field[1], field[3], field[2]]
    outliers = []
    for i, (val, (tab, _)) in enumerate(zip(medians, pairs), 1):
        diff = abs(val-float(tab))
        if diff > .10:
            outliers.append(i)
        else:
            check(diff < .02, "unexpected control discrepancy")
        print(f"Robson Table 3 row {i:2}: figure {val:7.3f}%, table {float(tab):5.2f}%")
    check(outliers == [6, 7, 10], "Robson figure/table residuals")
    check(all(pairs[a-1] == pairs[b-1] for a, b in ((1, 10), (6, 13), (7, 12))),
          "Robson repeated (median, mean) pairs")
    print("Robson discrepancies >0.10 pp:", *outliers)


def coefficients(path):
    # KDR13 data on Koelemeijer's Oxford page. Only check coverage/errors.
    digest = "c2fe12667265fd4fe36e9af82d527c3ca22293ea1fa600b72e4bdbd8a4a9dafa"
    modes = [(1, l) for l in range(11, 15)] + [(2, l) for l in (15, 16, 17, 25)] + [(3, 26)]
    blocks = {}
    for line in verified(path, digest).read_text(encoding="ascii").splitlines()[5:]:
        fields = line.split()
        if len(fields) == 2:
            key = tuple(map(int, fields))
            check(key not in blocks, "duplicate mode")
            blocks[key] = []
        elif fields:
            blocks[key].append(tuple(map(F, fields)))
    count, s2 = 0, []
    check(len(blocks) == 34, "file coverage")
    for mode in modes:
        block = blocks[mode]
        check(len(block) % 2 == 0, "paired lines")
        for j in range(0, len(block), 2):
            obs, err = block[j:j+2]
            check(len(obs) == len(err) == 2*(j+2)+1 and min(err) > 0, "c_st and errors")
            count += len(obs)
            if j == 0:
                s2.extend(err)
    check(count == 220 and len(s2) == 45, "component count")
    print("KDR13 Stoneley: 220 real fields, 45 at s=2, error range in microHz",
          float(min(s2)), float(max(s2)))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("supplement", type=Path, help="Richards et al. 2023 mmc1")
    ap.add_argument("--fig4", type=Path, help="Richards et al. article")
    ap.add_argument("--kdr", type=Path, nargs=2, metavar=("ARTICLE", "SUPPLEMENT"))
    ap.add_argument("--robson", type=Path, help="Robson et al. HAL v1 including cover")
    ap.add_argument("--cst", type=Path, help="Oxford cst-coef.dat")
    args = ap.parse_args()
    supp = verified(args.supplement, SUPP)
    data = parse_table(text(supp, 9), "S3")
    votes(data)
    if args.fig4:
        fig4(verified(args.fig4, RICH), data)
    scale(parse_table(text(supp, 2), "S1"))
    misfits = parse_table(text(supp, 15), "S4")
    stoneley(misfits)
    if args.fig4:
        fig_s10(supp, misfits)
    if args.kdr:
        koelemeijer(*args.kdr)
    if args.robson:
        robson(args.robson)
    if args.cst:
        coefficients(args.cst)


if __name__ == "__main__":
    main()
