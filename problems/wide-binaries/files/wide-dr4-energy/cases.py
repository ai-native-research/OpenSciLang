"""Finite set of counterfactuals. No catalogue rows or job metadata.
CC BY 4.0. dainuofei, using OpenAI Codex (GPT-6).
"""

import csv
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
RANGES = ("250-500", "500-1000", "1000-1500")
FACTORS = ("sky", "parallax", "motion", "sigma_p", "sigma_mu", "correlation")
CODES = "APMEWC"
POINT = ("x", "y", "b1", "c1", "b2", "c2", "f1", "f2")
DEPTH = {911596: 812, 1765948: 14}
ROOT = "x00"
END = "x63"


@dataclass(frozen=True)
class Case:
    label: str
    mask: int
    R: int = 5
    mass10: int = 11
    V: int | None = 50
    D: int | None = None
    mode: str = "normal"
    numerator: int = 1
    denominator: int = 1


# Same order, values, and units as the earlier three-dimensional calculation.
PREVIOUS = {
    "r3": (3, 10, 50, None),
    "r3plus": (3, 11, 50, None),
    "r5": (5, 10, 50, None),
    "main": (5, 11, 50, None),
    "r8": (8, 10, 50, None),
    "r8plus": (8, 11, 50, None),
    "same3": (3, 11, 50, 0),
    "same": (5, 11, 50, 0),
    "same8": (8, 11, 50, 0),
    "depth10": (5, 11, 50, 10),
    "depth100": (5, 11, 50, 100),
    "rv0": (5, 11, 0, None),
    "rv100": (5, 11, 100, None),
    "rv500": (5, 11, 500, None),
    "rv1000": (5, 11, 1000, None),
    "free3": (3, 11, None, None),
    "free": (5, 11, None, None),
    "free8": (8, 11, None, None),
}
# Covariance multipliers; standard errors are scaled by their square roots.
VARIANCE = {
    "lo": (9, 10),
    "f1002": (251001, 250000),
    "f1005": (40401, 40000),
    "f130": (169, 100),
    "hi": (1859, 1000),
    "double": (2, 1),
    "f150": (9, 4),
    "f160": (64, 25),
}


def label(version, model):
    if model == "main":
        return ROOT if version == "e" else END
    return version + "_" + model


def cases():
    for j in range(64):
        yield Case(f"x{j:02}", j)
    for version, mask in (("e", 0), ("a", 63)):
        for name, params in PREVIOUS.items():
            if name != "main":
                yield Case(label(version, name), mask, *params)
        for name, (num, den) in VARIANCE.items():
            yield Case(label(version, name), mask, numerator=num, denominator=den)
        for name in ("fixed", "diagonal"):
            yield Case(label(version, name), mask, mode=name)
    yield Case("a_float32", 63, mode="float32")
    # mask bit 2 selects the parallax contrast. In these four additional
    # runs, exchange the mean alone relative to the indicated cube corner.
    for mask in (53, 55, 61, 63):
        yield Case("mean" + str(mask), mask, mode="mean")


CASES = tuple(cases())
NAMES = tuple(c.label for c in CASES)
SPECS = {c.label: c for c in CASES}


def read(path):
    with path.open(encoding="ascii", newline="") as f:
        return list(csv.DictReader(f))


def save(out, name, rows):
    rows = list(rows)
    with (out / (name + ".csv")).open("x", encoding="ascii", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for item in rows:
            if item.keys() != rows[0].keys():
                raise ValueError(name)
            writer.writerow(item)
