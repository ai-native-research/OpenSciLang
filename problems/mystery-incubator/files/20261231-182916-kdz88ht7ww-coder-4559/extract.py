"""Reproduce Guerra & Reppert (2013) Fig. 3 and S2 bearings. Run with --fetch to retrieve missing PDFs."""
import argparse
import hashlib
import json
import math
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from urllib.request import urlopen

import pymupdf as pdf

SOURCES = {
    "main.pdf": (
        "https://cms-tenant2.umassmed.edu/globalassets/reppert-lab/publications/currentbiologycold.pdf",
        "c42d298cb52178658aca9df3b3c8b8a6fe7d4c105478b4de2f8b4b585d37c820"),
    "supp.pdf": (
        "https://www.umassmed.edu/globalassets/reppert-lab/publications/currentbiologysupplement.pdf",
        "639a23a1205447c391e1099120e827b8c41b0ed547fa01d1d57801f144d0b1aa"),
}

# Main PDF points, then S2 page pixels at 2x. Manual readings from check.py.
ORIGINAL = {
    "3B->S2C": ((332.3, 299.7), (452.5, 617.5),
                [(376, 694), (402, 714), (409, 717), (427, 722), (452, 725), (541, 681)]),
    "3C->S2D": ((331.5, 424.2), (804.5, 618.5),
                [(761, 719), (770, 722), (791, 727), (871, 706)]),
}
# Independent audit.py readings in native S2 image pixels (ticks, rim, dots).
NATIVE = {
    "3B->S2C": ((336.5, 848), (334.5, 844),
                [(489, 959), (334, 1035), (291, 1030), (259, 1021), (247, 1015), (201, 981)]),
    "3C->S2D": ((952.5, 851.5), (950.5, 848),
                [(1067, 1002), (928, 1039), (891, 1030), (876, 1025)]),
}


def source(name, fetch):
    url, digest = SOURCES[name]
    path = Path(name)
    missing = not path.exists()
    if missing and fetch:
        with urlopen(url, timeout=30) as response:
            data = response.read()
    else:
        data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected SHA-256 for {name}")
    if missing:
        with path.open("xb") as out:
            out.write(data)
    return pdf.open(stream=data, filetype="pdf")


def midpoint(r):
    return ((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2)


def vector_marks(paths, green, audit, origin):
    top = 260 if green else 385
    dots = []
    axes = []
    for path in paths:
        r, c, items = path["rect"], path["fill"], path["items"]
        if audit:
            if not (295 < r.x0 < 365 and top < r.y0 < top + 75):
                continue
            if len(items) == 4 and r.width > 64 and all(t[0] == "re" for t in items):
                axes.append((midpoint(items[2][1])[0], midpoint(items[0][1])[1]))
            if not (2.7 < r.width < 2.9 and 2.65 < r.height < 2.85 and len(items) > 100):
                continue
        else:
            if not (295 < r.x0 < 366 and origin[1] - 35 < r.y0 < origin[1]
                    and 2.6 < r.width < 2.9 and 2.6 < r.height < 3.2
                    and c and (c[1] > c[2]) == green):
                continue
        if c and c[0] < .01 and c[1] > .3:
            dots.append(midpoint(r))
    if audit:
        origin, = axes
    if len(dots) != (12 if green else 11):
        raise ValueError("Unexpected vector mark count")
    return origin, dots


def bearings(origin, dots):
    x, y = origin
    return sorted(math.degrees(math.atan2(u - x, y - v)) % 360 for u, v in dots)


def maximum(first, second):
    """Inclusive clockwise window [0,113], independent +/-5 per endpoint."""
    rows = [[i for i, x in enumerate(first, 1)
             if -10 <= (y - x + 180) % 360 - 180 <= 123] for y in second]
    # Retain one witness per reachable subset of used first dots.
    states = {0: []}
    for j, row in enumerate(rows, 1):
        for used, pairs in list(states.items()):  # skipping j is also allowed
            for i in row:
                bit = 1 << (i - 1)
                if not used & bit:
                    states.setdefault(used | bit, pairs + [(j, i)])
    best = max(states.values(), key=len)
    return dict(maximum=len(best), neighbors=rows, witness=best)


def extract(paths, image, name, mode):
    green = name == "3B->S2C"
    origin, center, points = ORIGINAL[name]
    audit = mode != "original"
    if audit:
        ticks, rim, points = NATIVE[name]
        center = ticks if mode == "ticks" else rim
    origin, dots = vector_marks(paths, green, audit, origin)
    for point in points:
        red, g, b = image.pixel(*point)
        if not (g > max(red, b) if green else b > max(red, g)):
            raise ValueError(f"Unexpected color at {point} in {name} ({mode})")
    raw = [bearings(origin, dots), bearings(center, points)]
    displayed = [[round(x, 2) for x in row] for row in raw]
    result = dict(origins=[origin, center], degrees=raw, displayed=displayed,
                  raw_test=maximum(*raw))
    if not audit:
        integers = [[int(Decimal(str(x)).quantize(Decimal("1"), rounding=ROUND_HALF_UP))
                     for x in row] for row in displayed]
        result.update(integers=integers, integer_test=maximum(*integers))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="download missing PDFs")
    args = parser.parse_args()
    with source("main.pdf", args.fetch) as paper, source("supp.pdf", args.fetch) as supp:
        paths = paper[2].get_drawings()
        page = supp[2]
        rendered = page.get_pixmap(matrix=pdf.Matrix(2, 2))
        xref, = [r[0] for r in page.get_images() if r[2:4] == (1260, 1098)]
        native = pdf.Pixmap(supp, xref)
        data = {mode: {name: extract(paths, image, name, mode) for name in ORIGINAL}
                for mode, image in [("original", rendered), ("ticks", native), ("rim", native)]}
        print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()

