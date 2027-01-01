"""Run from the bundle root with Python 3."""
import csv
import math
from decimal import Decimal, InvalidOperation
from itertools import product
from pathlib import Path
from statistics import mean

TOL = 1e-10
LEVELS = tuple(map(Decimal, ("0", ".1", ".5", "1")))
PAIRS = ("YY", "DY", "YD", "DD")
TARGETS = {
    "A": [n for n in range(3, 31) if n not in range(10, 15)],
    "B": range(35, 55),
}
FIELDS = ("F", "S", "rho", "E")


def read_scores(folder, baseline=False):
    path = Path(folder) / "scores.csv"
    levels = LEVELS[:1] if baseline else LEVELS
    expected = {
        (group, *key)
        for group, leaves in TARGETS.items()
        for key in product(leaves, "rv", PAIRS, (1, 2), levels)
    }
    columns = ["group", "leaf", "side", "pair", "d"]
    if not baseline:
        columns.append("alpha")
    rows = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        if sorted(reader.fieldnames or []) != sorted(columns + list(FIELDS)):
            raise ValueError(f"{path} unexpected header {reader.fieldnames}")
        for row in reader:
            where = f"{path} line {reader.line_num}"
            if None in row or None in row.values():
                raise ValueError(f"{where} wrong column count")
            try:
                alpha = Decimal(row.get("alpha", "0"))
                key = (row["group"], int(row["leaf"]), row["side"],
                       row["pair"], int(row["d"]), alpha)
                values = tuple(float(row[name]) for name in FIELDS)
            except (ValueError, InvalidOperation) as exc:
                raise ValueError(f"{where} invalid number") from exc
            if not alpha.is_finite() or not all(map(math.isfinite, values)):
                raise ValueError(f"{where} nonfinite number")
            if key not in expected or key in rows:
                raise ValueError(f"{where} duplicate or unexpected key {key}")
            f, s, rho, e = values
            if abs(e - (f - rho * s)) > TOL:
                raise ValueError(f"{where} E != F - rho*S for {key}")
            rows[key] = values
    missing = expected - rows.keys()
    if missing:
        raise ValueError(f"{path} missing {len(missing)} keys including {min(missing)}")
    return rows


def compare(label, actual, reference):
    worst = 0.0
    for key, values in reference.items():
        for field, a, b in zip(FIELDS, actual[key], values):
            error = abs(a - b)
            if error > TOL:
                raise ValueError(f"{label} {key} {field} mismatch {a} vs {b}")
            worst = max(worst, error)
    return f"{label} max absolute difference {worst:.3g}"


def sign(value):
    return "+" if value > 0 else "-" if value < 0 else "0"


def report(scores):
    print("| Group | Pair | Sides | Mean d1 E (0) | .1 | .5 | 1 | "
          "Increased (.1) | .5 | 1 | Omitted quires in order | "
          "LOO signs (0) | .1 | .5 | 1 |")
    print("|" + "---|" * 14)
    for group, leaves in TARGETS.items():
        for pair in PAIRS:
            keys = [(group, n, side, pair, 1) for n, side in product(leaves, "rv")]
            quires = [(key[1] - 1) // 8 + 1 for key in keys]
            omitted = sorted(set(quires))
            levels = [[scores[key + (alpha,)][-1] for key in keys] for alpha in LEVELS]
            means = [f"{mean(values):.10g}" for values in levels]
            increases = [sum(e > base for e, base in zip(values, levels[0]))
                         for values in levels[1:]]
            signs = [
                " ".join(sign(mean(e for e, q in zip(values, quires) if q != skip))
                         for skip in omitted)
                for values in levels
            ]
            cells = [group, pair, len(keys), *means, *increases,
                     " ".join(map(str, omitted)), *signs]
            print("| " + " | ".join(map(str, cells)) + " |")


def main():
    baseline = read_scores("check530", baseline=True)
    green = read_scores("green531")
    audit = read_scores("audit531")
    checks = [
        compare("green531 vs audit531", green, audit),
        compare("green531 vs check530 at alpha 0", green, baseline),
        compare("audit531 vs check530 at alpha 0", audit, baseline),
    ]
    print("All keys, finite values and E identities passed. " + ". ".join(checks) + ".")
    print("\nGreen531 d1 results. Increases use strict comparison with the same "
          "side at alpha 0. Each sign is the mean E sign after omitting the "
          "corresponding target quire.\n")
    report(green)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, csv.Error) as exc:
        raise SystemExit(f"Verification failed: {exc}") from exc
