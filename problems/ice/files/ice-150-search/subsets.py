"""Evaluate *all* subsets of the E1i lineage without running a new search.

Uses the archived interval bounds and classifications. Run without -O.
Only standard library imports, no extraction or code loading from archives.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import csv
import io
import json
import sys
from collections import Counter
from decimal import Decimal as D
from pathlib import Path
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
SOURCES = {
    "m": ".",
    "s": "extra",
    "l": "late",
    "w": "audit",
    "f": "recent",
    "z": "branches/gains",
    "y": "branches/follow/gains",
}
MODELS = "TVI"


def read(file):
    with file.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


class Row(NamedTuple):
    key: str
    ref: str
    energy: D
    lo: D
    hi: D
    core: int
    all4: int


def tables():
    out = {model: {} for model in MODELS}
    for tag, rel in SOURCES.items():
        folder = DATA / rel
        e = read(folder / "energies.csv")
        b = read(DATA / "extra/duplicate-bounds.csv" if tag == "l" else folder / "local.csv")
        assert len(e) == len(b)
        for i, (r, x) in enumerate(zip(e, b), 1):
            k, name = r["model"], r["source"]
            assert r["row"] == x["row"] == str(i) and k == x["model"]
            if tag != "l":
                assert x["source"] == name
            if name == "Z0":
                assert tag == "z"
                continue
            mid, err = D(r["E"]), D(x["table_error_upper"])
            assert name not in out[k] and 0 < err < D("6e-8")
            out[k][name] = Row(
                name, tag + str(i), mid, mid - err, mid + err, int(r["core"]), int(r["all4"])
            )
    assert all(len(x) == 143 and x.keys() == out["T"].keys() for x in out.values())
    return out


def lineage(data):
    """Follow actual generation, independently of classification after relaxation."""
    parents = {}
    main = read(HERE / "runs.csv")
    anchor = {r["id"]: r["start"] for r in main}
    for r in main:
        for name in r["products"].split():
            parents[name] = r["start"]
    wins = {
        r["model"] + s: r["source_" + s]
        for r in read(DATA / "gaps.csv")
        if r["through"] == "variants" and r["field"] == "core" and r["threshold"] == "10"
        for s in "iu"
    }
    assert len(wins) == 6
    for r in read(DATA / "audit/selection.csv"):
        run = r["run"]
        parents[r["source"]] = wins[run] if run in wins else anchor[run]
    for r in read(DATA / "branches/gains/origins.csv"):
        if r["source"] != "Z0":
            parents[r["source"]] = wins[r["tag"]]
    second = {r["tag"]: r["source"] for r in read(DATA / "branches/follow/starts.csv")}
    for r in read(DATA / "branches/follow/gains/origins.csv"):
        parents[r["source"]] = second[r["tag"]]
    assert set(parents) <= data.keys()
    group = set()
    for name in data:
        p, seen = name, set()
        while p in parents:
            assert p not in seen
            seen.add(p)
            p = parents[p]
        if "E1i" in seen:
            group.add(name)
    assert Counter(data[s].ref[0] for s in group) == {"m": 20, "w": 11, "z": 2}
    return {name: (parents[name] if name != "E1i" else None) for name in sorted(group)}


def brackets(data, labels):
    """Sufficient witnesses for both signs for all possible retained subsets."""
    grid = read(DATA / "recent/pools.csv")
    thresholds, hits = [], {}
    for k, d in data.items():
        ice = [r for r in d.values() if r.core >= 10]
        rival = [r for r in d.values() if r.core < 10]
        fixed = [r for r in rival if r.key not in labels]
        ulo = min(r.lo for r in rival)
        uhi = min(r.hi for r in fixed)
        cross = {
            r["pool"]: r
            for r in grid
            if r["model"] == k and r["field"] == "core" and r["threshold"] == "10"
        }
        for pool in ("all", "all-omit-E1i"):
            assert (ulo, uhi) == tuple(D(cross[pool][col]) for col in ("u_lo", "u_hi"))
        hits[k] = h = {r.key for r in ice if r.hi < ulo}
        assert h and h <= set(labels)
        a = max((r for r in ice if r.key in h), key=lambda r: r.hi)
        b = min((r for r in ice if r.key not in h), key=lambda r: r.lo)
        assert a.hi < ulo <= uhi < b.lo
        thresholds.append([k, len(h), a.key, b.key, a.hi, ulo, uhi, b.lo, ulo - a.hi, b.lo - uhi])
    assert hits["I"] < hits["V"] < hits["T"]
    return thresholds, hits


def add(states, key, weight, example):
    """Keep multiplicity and one shortest witness in each class."""
    if key in states:
        old, other = states[key]
        weight += old
        example = min((other, example), key=lambda s: (len(s), s))
    states[key] = (weight, example)


def merge(left, right):
    """Join disjoint choices: compare ranks, OR presence masks."""
    result = {}
    for (a, b, c, p), (n, ls) in left.items():
        for (i, j, k, q), (m, rs) in right.items():
            add(result, (min(a, i), min(b, j), min(c, k), p | q), n * m, tuple(sorted(ls + rs)))
    return result


def direct(data, labels, choice, field, n):
    """Re-evaluate the final witnesses with two interval minima."""
    keep = (data["T"].keys() - set(labels)) | set(choice)
    signs = ""
    for d in data.values():
        ice = [d[s] for s in keep if getattr(d[s], field) >= n]
        rival = [d[s] for s in keep if getattr(d[s], field) < n]
        assert rival
        if not ice:
            signs += "?"
        elif min(r.hi for r in ice) < min(r.lo for r in rival):
            signs += "-"
        else:
            assert min(r.lo for r in ice) > min(r.hi for r in rival)
            signs += "+"
    return signs


def count(data, parents, field, n, closed):
    """State consists of three best ranks and the set of models with an ice candidate."""
    pos, is_ice, fixed_best = [], [], []
    for d in data.values():
        ranking = sorted(d.values(), key=lambda r: (r.energy, r.key))
        positive = [getattr(r, field) >= n for r in ranking]
        # Break ties only *within* a class. For any possible first row,
        # require its upper bound below every later opposite-class lower bound.
        first = next(j for j, r in enumerate(ranking) if r.key not in parents)
        for j in range(first + 1):
            for l in range(j + 1, len(ranking)):
                if positive[j] != positive[l]:
                    assert ranking[j].hi < ranking[l].lo, (ranking[j], ranking[l])
        assert any(not x and r.key not in parents for r, x in zip(ranking, positive))
        fixed_best.append(first)
        pos.append({r.key: j for j, r in enumerate(ranking)})
        is_ice.append(positive)

    def presence(name):
        return sum(1 << k for k in range(3) if is_ice[k][pos[k][name]])

    mask = 0
    for name in data["T"].keys() - parents.keys():
        mask |= presence(name)
    states = {(*fixed_best, mask): (1, ())}
    seen = set()

    def branch(name):
        assert name not in seen
        seen.add(name)
        current = {(*(rank[name] for rank in pos), presence(name)): (1, (name,))}
        size = 1
        if closed:
            for child, parent in parents.items():
                if parent == name:
                    sub, s = branch(child)
                    current = merge(current, sub)
                    size *= s
        # Exclude the root of this branch and, if closed, all its descendants.
        add(current, (143, 143, 143, 0), 1, ())
        return current, size + 1

    total = 1
    for name, parent in parents.items():
        if not closed or parent is None:
            sub, s = branch(name)
            states = merge(states, sub)
            total *= s
    assert seen == parents.keys()
    signs = {}
    for (a, b, c, mask), (ways, witness) in states.items():
        text = "".join(
            "?" if not (mask >> k) & 1 else "-" if is_ice[k][i] else "+"
            for k, i in enumerate((a, b, c))
        )
        add(signs, text, ways, witness)
    assert sum(v[0] for v in signs.values()) == total
    for sign, (_, choice) in signs.items():
        if closed:
            assert all(not parents[s] or parents[s] in choice for s in choice)
        assert direct(data, parents, choice, field, n) == sign
    return signs


def render(rows):
    buf = io.StringIO()
    csv.writer(buf, lineterminator="\n").writerows(rows)
    return buf.getvalue()


def main():
    data = tables()
    labels = lineage(data["T"])
    ranges, hits = brackets(data, labels)
    table = [
        [
            "model",
            "n",
            "last_hit",
            "next_ice",
            "hit_hi",
            "u_lo",
            "u_hi",
            "rest_lo",
            "hit_margin",
            "rest_margin",
        ],
        *ranges,
    ]
    print(render(table), end="")
    membership = [["source", "parent", "T", "V", "I", "hit_T", "hit_V", "hit_I"]]
    for name in labels:
        membership.append(
            [
                name,
                labels[name],
                *(d[name].ref for d in data.values()),
                *(int(name in hits[k]) for k in MODELS),
            ]
        )
    sizes = [2 ** (len(labels) - len(hits[k])) for k in MODELS]
    a, b, c = sizes
    predicted = {"+++": a, "-++": b - a, "--+": c - b, "---": 2 ** len(labels) - c}
    result = [["choice", "field", "threshold", "signs_TVI", "subsets", "min_kept", "witness"]]
    for field in ("core", "all4"):
        for n in (10, 15, 20, 22):
            for closed in (False, True):
                counts = count(data, labels, field, n, closed)
                if field == "core" and n == 10 and not closed:
                    assert {s: v[0] for s, v in counts.items()} == predicted
                for text, (ways, witness) in sorted(counts.items()):
                    result.append(
                        [
                            "linked" if closed else "free",
                            field,
                            n,
                            text,
                            ways,
                            len(witness),
                            " ".join(witness),
                        ]
                    )
    print(render(result), end="")
    if sys.argv[1:] == ["--print-only"]:
        print(render(membership), end="")
        return
    assert not sys.argv[1:]
    for f, rows in zip(("separation", "membership", "signs"), (table, membership, result)):
        assert render(rows) == (DATA / "subsets" / (f + ".csv")).read_text(encoding="utf-8")
    claim = json.loads((HERE / "claim.json").read_text(encoding="utf-8"))
    examples = {r["name"]: r for r in claim["cases"] if r["kind"] == "example"}
    for row in ranges:
        case = examples[row[0]]
        assert case["expected"] is True
        assert [D(case["inputs"][key]) for key in table[0][4:8]] == row[4:8]
    print("PASS: archived input intervals, two sign counts at core 10, claim inputs")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("retain assertions")
    main()
