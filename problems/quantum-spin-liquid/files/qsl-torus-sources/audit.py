"""Offline literature comparison, Python >=3.10. dainuofei, OpenAI Codex (GPT-6), CC BY 4.0."""

import argparse
import csv
import hashlib
import io
import re
import sys
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

import geometry

DATA = Path(__file__).with_name("energies.csv")
PUBLIC_SHA256 = "948229554f825bc42727fd4903095e1d09b6a1a8ad8312b011e1becd1e45474f"
FIELDS = [
    "source",
    "L",
    "g",
    "pdf_page",
    "locator",
    "method",
    "kind",
    "trace",
    "bc",
    "unit",
    "raw",
    "sigma_raw",
    "var_raw",
]
DERIVED = ["e", "printed_error", "step", "base", "delta", "flag", "overlap", "gt_count"]
G4 = (40, 45, 50, 55)
G7 = (*G4, 60, 65, 70)
FLAGS = ("GT", "EQ", "fine", "small", "same")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def show(x):
    """20 decimal places for display only, trim zeros. Decisions use fractions."""
    if x is None:
        return ""
    with localcontext() as ctx:
        ctx.prec = 40
        return format(Decimal(x.numerator) / x.denominator, ".20f").rstrip("0").rstrip(".")


def decode(raw, L, unit):
    match = re.fullmatch(r"(-?\d+\.(\d+))(?:\((\d+)\))?", raw)
    require(match and L in (4, 6), f"bad cell {raw!r}, L={L}")
    number, frac, parens = match.groups()
    scale = {"E": F(1, L * L), "e": F(1), "-e": F(-1), "Pauli": F(1, 4 * L * L)}[unit]
    step = abs(scale) / 10 ** len(frac)
    return F(number) * scale, step, step * int(parens) if parens else None


class Cell:
    def __init__(self, row):
        self.row = row
        self.L = int(row["L"])
        self.g = int(row["g"].replace(".", ""))  # multiples of 0.01
        require(re.fullmatch(r"\d\.\d\d", row["g"]), f"bad g {row}")
        self.name = row["source"] + "/" + row["method"]
        self.kind, self.trace = row["kind"], row["trace"]
        self.value, self.step, self.error = decode(row["raw"], self.L, row["unit"])
        require(
            row["bc"] == ("context" if row["source"] in ("Th", "Mis", "L22") else "P"),
            f"geometry flag {row}",
        )
        if row["unit"] == "Pauli":
            require(row["source"] == "VB" and self.error is None, "Pauli flag")
            if row["sigma_raw"]:
                self.error = F(row["sigma_raw"]) / (4 * self.L**2)
        else:
            require(not row["sigma_raw"] and not row["var_raw"], f"unexpected error {row}")

    def difference(self, other):
        delta = self.value - other.value
        lo, hi = sorted([self.step, other.step])
        d = abs(delta)
        if d > hi:
            flag = "GT"
        elif d == hi:
            flag = "EQ"
        elif d > lo:
            flag = "fine"
        elif d:
            flag = "small"
        else:
            flag = "same"
        return delta, flag, "yes" if 2 * d <= hi + lo else "no"


def reference(group):
    # Fixed source order, irrespective of sign or size of any discrepancy.
    for tag in ("S/ED", "S/A1", "S/B1", "VB/ED", "Wei/ED", "W16/ED", "Bec/ED", "Th/ED"):
        if tag in group and group[tag].kind == "ED":
            return group[tag]
    raise ValueError(f"no reference for {list(group)}")


def derived(cell, group):
    base = reference(group)
    delta, flag, overlap = cell.difference(base)
    gt = sum(cell.difference(b)[1] == "GT" for b in group.values())
    return [
        show(cell.value),
        show(cell.error),
        show(cell.step),
        base.name,
        show(delta),
        flag,
        overlap,
        str(gt),
    ]


def collect(rows):
    groups = defaultdict(dict)
    for row in rows:
        require(all(row.get(k) for k in FIELDS[:-2]), f"incomplete row {row}")
        cell = Cell(row)
        group = groups[cell.L, cell.g]
        require(cell.name not in group, f"duplicate {row}")
        group[cell.name] = cell
    return dict(groups)


def order(row):
    return int(row["L"]), F(row["g"]), row["source"] != "S", row["source"], row["method"]


def rebuild(rows):
    """Copy only the 13 input fields. Recompute all eight derived fields in the new sample."""
    records = ({k: row[k] for k in FIELDS} for row in rows)
    groups = collect(sorted(records, key=order))
    for group in groups.values():
        for c in group.values():
            c.row.update(zip(DERIVED, derived(c, group), strict=True))
    return groups


def _canonical_csv(groups):
    """Canonical UTF-8/LF representation. The optional sample is checked in memory only."""
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=FIELDS + DERIVED, lineterminator="\n")
    writer.writeheader()
    for key in sorted(groups):
        writer.writerows(c.row for c in groups[key].values())
    return out.getvalue()


def sample_digest(groups):
    return hashlib.sha256(_canonical_csv(groups).encode("utf-8")).hexdigest()


def energy_csv(groups):
    public_output(groups)
    return _canonical_csv(groups)


def public_rows(path=DATA):
    """Read only the distributed observations, never any optional local records."""
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        require(reader.fieldnames == FIELDS + DERIVED, "column headers")
        rows = list(reader)
    require(len(rows) == 502 and all(r["source"] != "Th" for r in rows), "public sample only")
    require(
        all(None not in row and all(v is not None for v in row.values()) for row in rows),
        "wrong CSV row width",
    )
    require(rows == sorted(rows, key=order), "noncanonical row order")
    return rows


def read(path=DATA):
    groups = collect(public_rows(path))
    verify_rows(groups)
    require(sample_digest(groups) == PUBLIC_SHA256, "public CSV fingerprint")
    return groups


def verify_rows(groups):
    for (L, g), group in groups.items():
        for c in group.values():
            require(
                [c.row[k] for k in DERIVED] == derived(c, group),
                f"derived values disagree for {c.name}",
            )
            if c.trace in ("own", "?", "Richter", "data", "data:Tree", "data:Nomura", "data:NI"):
                continue
            if c.trace == "S/missing":
                require(
                    (L, g, c.name) == (6, 45, "Chen/ED")
                    and not any(t.startswith("S/") for t in group),
                    "unexpected reference gap",
                )
                continue
            b = group[c.trace]
            require(b.trace == "own" and c.kind == b.kind, f"trace {c.row}")
            # Quoted values may be re-rounded, have missing errors, or change digits.
            if c.name == "Wang/EMC":
                require(c.row["raw"] == re.sub(r"[()]", "", b.row["raw"]), c.name)
            elif c.name == "Wang/CNN":
                require(c.row["raw"] == b.row["raw"].split("(")[0], c.name)
            elif c.name in ("EPS/ED", "EPS/ED-II", "Hu/p2-text", "Wei/ED-site", "Lin/ED-text"):
                require(c.difference(b)[2] == "yes", f"re-rounding {c.name}")
            else:
                require(
                    (c.value, c.error, c.step) == (b.value, b.error, b.step),
                    f"unexpected change {c.name} -> {c.trace}",
                )


def public_output(groups):
    require(
        all(c.row["source"] != "Th" for group in groups.values() for c in group.values()),
        "row-level exports are limited to the public sample",
    )


def pairs(groups, writer=None, alerts_only=False):
    if writer:
        public_output(groups)
        writer.writerow(
            [
                "L",
                "g",
                "i",
                "kind_i",
                "trace_i",
                "j",
                "kind_j",
                "trace_j",
                "delta_i_j",
                "finer",
                "coarser",
                "flag",
                "overlap",
            ]
        )
    stats, ed = Counter(), Counter()
    for (L, g), group in sorted(groups.items()):
        for a, b in combinations(group.values(), 2):
            delta, flag, overlap = a.difference(b)
            stats[flag] += 1
            if a.kind == b.kind == "ED":
                ed[flag] += 1
            alert = a.kind == b.kind == "ED" and overlap == "no"
            if writer and (not alerts_only or alert):
                lo, hi = sorted([a.step, b.step])
                writer.writerow(
                    [
                        L,
                        a.row["g"],
                        a.name,
                        a.kind,
                        a.trace,
                        b.name,
                        b.kind,
                        b.trace,
                        show(delta),
                        show(lo),
                        show(hi),
                        flag,
                        overlap,
                    ]
                )
    return stats, ed


def alerts(groups):
    out = io.StringIO()
    pairs(groups, csv.writer(out, lineterminator="\n"), alerts_only=True)
    data = out.getvalue()
    counts = Counter(r["flag"] for r in csv.DictReader(io.StringIO(data)))
    require(counts == {"GT": 36, "EQ": 1, "fine": 19}, "ED alert counts")
    return data


def ed_summary(groups, *, local=False, writer=None):
    """Validate ED counts in either sample. A breakdown by group is public-only."""
    if writer is not None:
        require(not local, "public groups only")
        public_output(groups)
        writer.writerow(
            [
                "L",
                "g",
                "base",
                "bc",
                "unit",
                "raw",
                "e",
                "n_ED",
                "n_P",
                "n_P_own",
                "pairs",
                "GT",
                "EQ",
                "over_finer",
                "disjoint",
                "span",
            ]
        )
    totals, disjoint = Counter(), Counter()
    alerts_at = []
    for (L, g), group in sorted(groups.items()):
        b = reference(group)
        ed = [c for c in group.values() if c.kind == "ED"]
        periodic = [c for c in ed if c.row["bc"] == "P"]
        own = [c for c in periodic if c.trace == "own"]
        counts = Counter()
        for left, right in combinations(ed, 2):
            delta, flag, overlap = left.difference(right)
            counts["pairs"] += 1
            counts[flag] += 1
            counts["over_finer"] += abs(delta) > min(left.step, right.step)
            if overlap == "no":
                counts["disjoint"] += 1
                disjoint[flag] += 1
        if counts["GT"]:
            alerts_at.append((L, g))
        totals.update(counts)
        totals["cells"] += len(ed)
        totals["singles"] += len(ed) == 1
        totals["without_P"] += not periodic
        if writer is not None:
            values = [c.value for c in ed]
            writer.writerow(
                [
                    L,
                    b.row["g"],
                    b.name,
                    b.row["bc"],
                    b.row["unit"],
                    b.row["raw"],
                    show(b.value),
                    len(ed),
                    len(periodic),
                    len(own),
                    counts["pairs"],
                    counts["GT"],
                    counts["EQ"],
                    counts["over_finer"],
                    counts["disjoint"],
                    show(max(values) - min(values)) if len(ed) > 1 else "",
                ]
            )
    require(alerts_at == [(6, g) for g in (40, 60, 65, 70, 80, 90, 100)], "groups with ED GT")
    expected = (218, 661, 403, 23, 17) if local else (177, 613, 365, 16, 0)
    require(
        tuple(totals[k] for k in ("cells", "pairs", "over_finer", "singles", "without_P"))
        == expected,
        "ED sample or precision totals",
    )
    require(disjoint == {"GT": 36, "EQ": 1, "fine": 19} and totals["GT"] == 36, "ED alerts")
    return totals


def ed_groups(groups):
    out = io.StringIO()
    ed_summary(groups, writer=csv.writer(out, lineterminator="\n"))
    return out.getvalue()


def concavity(sequence):
    """All triples. Positive slack means middle point above the chord."""
    return [
        (v - ((c - b) * u + (b - a) * w) / (c - a), a, b, c)
        for (a, u), (b, v), (c, w) in combinations(sorted(sequence.items()), 3)
    ]


def provenance(groups, report):
    """Count aliases explicitly. Labels describe reported provenance, not independence."""
    at_s = []
    for g in (0, 50, 55, 60):
        cells = [c for c in groups[6, g].values() if c.kind == "ED"]
        cited = sum(c.row["source"] == "S" or c.trace in ("S/A1", "S/B1") for c in cells)
        at_s.append((g, len(cells), cited))
    require(at_s == [(0, 12, 8), (50, 17, 10), (55, 14, 9), (60, 13, 6)], "S aliases")
    report("ED provenance, L=6: (g*100, cells, linked to S)", at_s)

    for labels, expected in [
        (None, (46, 163, 487, 33, 53)),
        (("own", "data", "Richter", "?"), (46, 108, 130, 19, 32)),
        (("own", "data", "Richter"), (45, 98, 91, 13, 24)),
        (("own",), (33, 57, 32, 8, 12)),
    ]:
        subset = {
            key: {
                k: c
                for k, c in group.items()
                if c.kind == "ED" and c.row["bc"] == "P" and (labels is None or c.trace in labels)
            }
            for key, group in groups.items()
        }
        count = sum(map(len, subset.values()))
        stats, _ = pairs(subset)
        active = sum(bool(g) for g in subset.values())
        disjoint = sum(
            a.difference(b)[2] == "no"
            for group in subset.values()
            for a, b in combinations(group.values(), 2)
        )
        require(
            (active, count, sum(stats.values()), stats["GT"], disjoint) == expected,
            "trace filter",
        )
        conflicts = Counter(
            tuple(sorted([a.row["source"], b.row["source"]]))
            for group in subset.values()
            for a, b in combinations(group.values(), 2)
            if a.difference(b)[1] == "GT"
        )
        report(
            "ED provenance, PBC",
            labels or "all",
            active,
            "groups",
            count,
            "cells",
            sum(stats.values()),
            "pairs, GT",
            stats["GT"],
            "disjoint",
            disjoint,
            dict(conflicts),
        )
        if labels == ("own",):
            require(all(set(subset[4, g]) == {"S/ED"} for g in (55, 60)), "4x4 P own")
            require(conflicts == {("Gol", "S"): 5, ("Gol", "Wei"): 3}, "remaining conflicts")


def printed_digits(groups, report):
    """Selected near-boundary comparisons in the text, all in signed per-site units."""
    g = groups[4, 55]
    s, w = g["S/ED"], g["W16/ED"]
    touch = s.value - s.step / 2
    require(
        touch == w.value + w.step / 2 == F("-0.5235945")
        and w.row["raw"] == g["L22/ED-App"].row["raw"],
        "4x4 .55",
    )
    g = groups[4, 40]
    diff = g["S/ED"].value - g["VB/ED"].value
    require(diff == F("0.7734375e-6") and g["S/ED"].difference(g["VB/ED"])[2] == "no", "4x4 .40")
    report("4x4 .55 contact, .40 S minus VB", show(touch), show(diff))
    g = groups[6, 45]
    w, c, wei = g["W16/ED"], g["Chen/ED"], g["Wei/ED"]
    require(
        w.row["raw"] == c.row["raw"]
        and abs(w.value - wei.value) < w.step / 2
        and c.trace == "S/missing",
        "6x6 .45 value and attribution",
    )
    report("6x6 .45 W16 or Chen minus Wei", show(w.value - wei.value))
    g = groups[6, 40]
    b = g["Bec/ED"]
    edge = b.value - b.step / 2
    beyond = [edge - g[name].value for name in ("Wei/ED", "VB/ED")]
    require(
        edge == F("-0.529745") and all(F("5e-9") < x < F("6e-9") for x in beyond),
        "Bec half-step edge",
    )
    report(
        "6x6 .40 Bec lower edge, edge minus Wei and VB", show(edge), *(show(v) for v in beyond)
    )
    g = groups[6, 0]
    require(
        g["S26/Lanczos"].kind == "sign"
        and -g["S26/Lanczos"].value == g["S26/SSE"].value == g["RSH/ED"].value,
        "S26 magnitude",
    )


def audit(groups, report=print, *, local=False):
    """The optional calculation runs the same checks with separate sample denominators."""
    cells = [v for group in groups.values() for v in group.values()]
    n_sources = len({c.row["source"] for c in cells})
    expected = (63, 543, 23, 41) if local else (46, 502, 22, 0)
    require(
        (len(groups), len(cells), n_sources, sum(c.row["source"] == "Th" for c in cells))
        == expected,
        "table coverage",
    )
    report(len(groups), "(L,g) groups,", len(cells), "cells,", n_sources, "sources")
    periodic = {
        k: {name: c for name, c in group.items() if c.row["bc"] == "P"}
        for k, group in groups.items()
    }
    ps, pe = pairs(periodic)
    require(
        (sum(map(len, periodic.values())), sum(ps.values()), sum(pe.values()))
        == (473, 7204, 487),
        "strict periodic sample",
    )
    report("P only: 473 rows,", sum(ps.values()), "pairs,", sum(pe.values()), "ED pairs")
    provenance(groups, report)
    printed_digits(groups, report)
    stats, ed = pairs(groups)
    summary = ed_summary(groups, local=local)
    expect_all = (7102, 133, 611, 29, 312) if local else (7055, 131, 560, 27, 303)
    expect_ed = (36, 31, 366, 25, 203) if local else (36, 31, 328, 23, 195)
    require(stats == dict(zip(FLAGS, expect_all)), "pairs")
    require(
        ed == dict(zip(FLAGS, expect_ed)) and all(ed[k] == summary[k] for k in FLAGS), "ED pairs"
    )
    require(sum(int(c.row["gt_count"]) for c in cells) == 2 * stats["GT"], "GT row counts")
    require(
        Counter(c.row["unit"] for c in cells)
        == {"e": 419 if local else 378, "E": 20, "-e": 2, "Pauli": 102},
        "unit totals",
    )
    size4 = (4, 156, 43, 105, 26) if local else (4, 115, 26, 105, 26)
    for L, n, ng, np, ngp in [size4, (6, 387, 20, 368, 20)]:
        subset = [c for c in cells if c.L == L]
        pbc = [c for c in subset if c.row["bc"] == "P"]
        require(
            (len(subset), len({c.g for c in subset}), len(pbc), len({c.g for c in pbc}))
            == (n, ng, np, ngp),
            "coverage by boundary",
        )
        report("L", L, "all cells, g, P cells, P g", n, ng, np, ngp)
    report(
        "pairs incl. controls",
        sum(stats.values()),
        dict(stats),
        "ED pairs incl. repeats",
        sum(ed.values()),
        dict(ed),
    )
    report(
        "ED cells, over finer step, disjoint, singletons",
        *(summary[k] for k in ("cells", "over_finer", "disjoint", "singles")),
    )

    def val(L, g, key=None):
        group = groups[L, g]
        return (group[key] if key else reference(group)).value

    check = F("-11.2284832") / 16  # given in the question, never used to select data
    ctr = {c.name: c.value - check for c in groups[4, 0].values() if c.kind == "ED"}
    require(
        {k for k, d in ctr.items() if abs(d) > F("1e-5")} == {"EPS/ED-II"},
        "only the coarse four-decimal reprint misses the comparator",
    )
    require(
        val(4, 0, "VB/ED") == check
        and abs(val(4, 0, "EPS/ED-II") - check) < groups[4, 0]["EPS/ED-II"].step / 2,
        "VB normalization and rounding control",
    )
    require(
        all(
            abs(v - check) > F("1e-5")
            for v in (
                val(4, 0) * 4,
                val(4, 0) * 16,
                val(4, 0) / 4,
                val(4, 0) / 16,
                -val(4, 0),
                val(4, 0) * 2,
            )
        ),
        "scale control",
    )
    report(
        "public 4x4 g=0 ED minus prompt /16", {k: show(d) for k, d in ctr.items() if k != "Th/ED"}
    )
    for L in (4, 6):
        for g in (0, 50, 55, 60):
            require(reference(groups[L, g]).row["source"] == "S", "missing S")
    for g in (0, 50, 55, 60, 65, 70, 80, 90, 100):
        group = groups[6, g]
        vals = sorted((group[k].value, k) for k in ("S/A1", "S/B1"))
        require(
            reference(group).name == vals[0][1] and group[vals[1][1]].kind == "sector",
            f"branch at {g}",
        )
    report(
        "S B1 - A1, 1e-6",
        {
            g: show((val(6, g, "S/B1") - val(6, g, "S/A1")) * 10**6)
            for g in (0, 50, 55, 60, 65, 70, 80, 90, 100)
        },
    )
    series = [
        (4, "S"),
        (6, "S"),
        (6, "Wei"),
        (6, "Gol"),
        (4, "VB"),
        (6, "VB"),
        (4, "W16"),
        (6, "W16"),
        (6, "Bec"),
    ]
    if local:
        series.append((4, "Th"))
    n_triples = 0
    for L, name in series:
        line = {
            g: c.value
            for (l, g), group in groups.items()
            for c in group.values()
            if l == L
            and c.row["source"] == name
            and c.kind == "ED"
            and c.trace in ("own", "data", "?", "Richter")
        }
        margins = concavity(line)
        n_triples += len(margins)
        minimum, *indices = min(margins)
        require(minimum >= 0, f"concavity {L} {name}")
        if name != "Th":
            report("concavity", L, name, len(margins), "minimum", show(minimum), indices)
    require(n_triples == (13478 if local else 2818), "concavity coverage")
    report("concavity triples", n_triples)
    margins = []
    for tag in ("S", "Wei", "Gol"):
        key = None if tag == "S" else tag + "/ED"
        mid = (val(6, 55, key) + val(6, 65, key)) / 2
        report(
            "g=.60 chord",
            tag,
            show(mid),
            "Mor ED, trial minus chord",
            *(show(val(6, 60, k) - mid) for k in ("Mor/ED", "Mor/mVMC")),
        )
        # Each endpoint and the target centre can move independently by 1e-5.
        margins.extend(mid - val(6, 60, k) - 2 * F("1e-5") for k in ("Mor/ED", "Mor/mVMC"))
    require(min(margins) == F("0.0026465"), "chord sensitivity")
    report("smallest remaining Mor chord gap", show(min(margins)))
    target = val(6, 60, "Mor/ED")
    require(val(6, 60) > target > val(6, 65) and target == val(6, 50), "not unique by continuity")
    for g in (50, 60):
        p = val(6, g, "Bec/pBCS")
        e = val(6, g, "Bec/ED")
        num, den = abs(val(6, 60, "Mor/mVMC") - e), abs(p - e)
        report(
            "Mor mVMC / Bec pBCS absolute errors vs Bec exact, g*100",
            g,
            show(num),
            show(den),
            show(num / den),
        )
        # Sensitivity, not confidence limits. Bound the two distances separately.
        err = groups[6, g]["Bec/ED"].step / 2
        dn = groups[6, 60]["Mor/mVMC"].error + err
        dd = groups[6, g]["Bec/pBCS"].error + err
        require(num > dn and den > dd, "ratio test")
        report(
            "conservative ratio range",
            show((num - dn) / (den + dd)),
            show((num + dn) / (den - dd)),
        )
        report(
            "Mor numbers as printed relative to S at g*100 =",
            g,
            *(show(val(6, 60, k) - val(6, g)) for k in ("Mor/ED", "Mor/mVMC")),
        )
    diffs = {
        g: (val(6, g, "Gol/ED") - val(6, g)) * 10**6
        for (L, g), group in groups.items()
        if L == 6 and "Gol/ED" in group and g != 45
    }
    require(
        [g for g in sorted(diffs) if abs(diffs[g]) > 1] == [65, 70, 80, 90, 100],
        "Gol-S conflicts",
    )
    report("Gol-S ED, 1e-6", {g: show(d) for g, d in diffs.items()})
    report(
        "Gol-Wei ED, 1e-6",
        {g: show((val(6, g, "Gol/ED") - val(6, g, "Wei/ED")) * 10**6) for g in G7},
    )
    # Half a printed step on each side plus 1e-6 * |S| as an
    # illustrative allowance for S. It is not a certified error bound.
    remaining = []
    for g in (65, 70, 80, 90, 100):
        high = max(val(6, g, k) for k in ("S/A1", "S/B1"))
        other = (val(6, g, "Gol/ED") - high) * 10**6
        require(other < -1 and (diffs[g] < -1 if g == 65 else diffs[g] > 1), "Gol bracket")
        remaining.append(abs(diffs[g]) - 1 - abs(val(6, g)))
        report("g*100", g, "Gol minus higher S branch in 1e-6", show(other))
    require(min(remaining) == F("0.413513"), "Gol sensitivity")
    report("minimum residual in 1e-6, hypothetical S allowance", show(min(remaining)))
    for g, p in zip(G7, ["5.4", "7.5", "10.6", "14.8", "9.2", "0.16", "0.69"]):
        v = val(6, g, "Wei/ED")
        if g != 45:
            require(abs(val(6, g) - v) <= F("5e-7"), "Wei vs S")
        gap = 10000 * (val(6, g, "Wei/chi4096") - v) / abs(v)
        # Vary both printed totals independently by half their last digit.
        x, y = -36 * v, -36 * val(6, g, "Wei/chi4096")
        h = F("0.00000005")
        low = 10000 * (1 - (y + h) / (x - h))
        high = 10000 * (1 - (y - h) / (x + h))
        hp = F(1, 2 * 10 ** len(p.split(".")[1]))
        match = low <= F(p) + hp and high >= F(p) - hp
        require(match == (g != 60), f"Wei relative gap {g}")
        if not match:
            report("Wei relative gap 1e-4", g, show(gap), [show(low), show(high)], "vs", p)
    for g in G4:
        v = val(6, g, "Wei/ED")
        for methods in (
            ("Gong/M4096", "Gong/M6144", "Gong/M8192", "Gong/Minf"),
            ("Hu/p0", "Hu/p1", "Hu/p2", "Hu/var0"),
        ):
            seq = [val(6, g, m) - v for m in methods]
            require(seq[0] > seq[1] > seq[2] > 0, "finite sequence")
            report(
                "g*100",
                g,
                methods[0].split("/")[0],
                "minus Wei in 1e-6",
                *(show(x * 10**6) for x in seq),
            )
    below = [
        (c.L, c.g, c.name)
        for c in cells
        if "/" not in c.trace and c.kind == "trial" and c.value < val(c.L, c.g)
    ]
    report("finite trial centers below reference", below)
    above = set()
    between = set()
    for g in (65, 70, 80, 90, 100):
        a, b = val(6, g, "S/A1"), val(6, g, "S/B1")
        for key in ("Wei/chi4096", "VB/DMRG"):
            if key not in groups[6, g]:
                continue
            estimate = val(6, g, key)
            if min(a, b) < estimate < max(a, b):
                between.add((g, key))
            elif estimate > max(a, b):
                above.add((g, key))
            else:
                raise ValueError(f"DMRG below or at ED branch: {g} {key}")
            report("g*100", g, key, "minus S/A1 in 1e-6", show(10**6 * (estimate - a)))
    require(above == {(65, "Wei/chi4096"), (70, "VB/DMRG")}, "DMRG above both")
    require(
        between == {(70, "Wei/chi4096"), (80, "VB/DMRG"), (90, "VB/DMRG"), (100, "VB/DMRG")},
        "DMRG bracket",
    )
    for g in (50, 55, 60):
        require(
            val(6, g, "Chen/RBM")
            > val(6, g, "Chen/p1")
            > val(6, g, "Chen/p2")
            > val(6, g, "Wei/ED"),
            f"Chen Lanczos sequence {g}",
        )
    for g in (50, 55):
        for d in range(2, 7 + (g == 55)):
            require(
                val(6, g, f"Lin/PEPS{d}") > val(6, g, f"Lin/GFMC{d}") > val(6, g, "Wei/ED"),
                f"Lin GFMC improvement at D={d}",
            )
    require(val(6, 50, "Fan/D1") > val(6, 50, "Fan/D20") > val(6, 50, "Wei/ED"), "Fan endpoints")
    require(all(c.value < val(c.L, c.g) for c in cells if c.kind == "bound"), "SDP lower side")
    for L, printed in [(4, "0.0018141"), (6, "0.0063317")]:

        def gap(key, L=L):
            mc = val(L, 0, key)
            return (mc - val(L, 0, "Wang/SDP")) / abs(mc)

        require(
            abs(gap("Wang/EMC") - F(printed)) < F("5e-8") < abs(gap("S97/SSE1") - F(printed)),
            "IX",
        )
        report(
            "Wang IX relative gap using EMC / S97",
            L,
            show(gap("Wang/EMC")),
            show(gap("S97/SSE1")),
        )
    for g, p in zip(
        (20, 40, 45, 50, 55, 60, 80, 100),
        ["00905", "01489", "01998", "02213", "02993", "04087", "03495", "02914"],
    ):
        b = val(6, g, "Wang/SDP")
        choices = [
            key
            for key in ("Wang/CNN", "Wang/ED", "Wei/ED")
            if key in groups[6, g]
            and abs((val(6, g, key) - b) / abs(val(6, g, key)) - F("0." + p)) <= F("0.000005")
        ]
        report("Wang XI gap consistent with", g, choices)
        if g == 80:
            ed_abs = -val(6, g, "Wang/ED")
            upper = (-b + F("5e-9")) / (ed_abs - F("5e-7")) - 1
            require(upper < F("0.034945") and not choices, "XI 0.80 rounding")
            report(
                "Wang XI 0.80 exact column, maximum under nearest rounding",
                show(-b / ed_abs - 1),
                show(upper),
            )
        elif g == 45:
            require(choices == ["Wang/CNN"], "XI 0.45 missing exact")
            report("Wang XI 0.45 using NN", show(b / val(6, g, "Wang/CNN") - 1))
        else:
            require("Wang/ED" in choices, f"XI {g}")

    return stats, ed, summary, n_triples


def verify_public(groups, report=print):
    require(
        alerts(groups) == DATA.with_name("ed_alerts.csv").read_text(encoding="utf-8"),
        "re-run --alerts and compare",
    )
    require(
        ed_groups(groups) == DATA.with_name("ed_groups.csv").read_text(encoding="utf-8"),
        "re-run --groups and compare",
    )
    return audit(groups, report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--energies", action="store_true", help="recompute public columns from the input fields"
    )
    mode.add_argument(
        "--alerts", action="store_true", help="emit ED pairs with disjoint rounding intervals"
    )
    mode.add_argument(
        "--groups", action="store_true", help="emit ED lookup and counts by L and g"
    )
    mode.add_argument("--pairs", action="store_true", help="emit all unordered pairs to stdout")
    args = parser.parse_args()
    if args.energies:
        table = rebuild(public_rows())
        verify_rows(table)
    else:
        table = read()
    if any(vars(args).values()):
        public_output(table)
        require(sample_digest(table) == PUBLIC_SHA256, "public CSV fingerprint")
        audit(table, lambda *messages: None)
        if args.energies:
            sys.stdout.write(energy_csv(table))
        elif args.alerts:
            sys.stdout.write(alerts(table))
        elif args.groups:
            sys.stdout.write(ed_groups(table))
        elif args.pairs:
            pairs(table, csv.writer(sys.stdout, lineterminator="\n"))
    else:
        geometry.verify()
        verify_public(table)
        print("OK")
