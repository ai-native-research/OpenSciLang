"""Use only the released classifications to regenerate the summary tables.
CC BY 4.0. dainuofei with OpenAI Codex (GPT-6).
"""

import argparse
from collections import Counter
from itertools import permutations, product
from math import factorial
from pathlib import Path

from cases import (
    CASES,
    CODES,
    END,
    FACTORS,
    NAMES,
    PREVIOUS,
    RANGES,
    ROOT,
    VARIANCE,
    label,
    read,
    save,
)


def require(x):
    if not x:
        raise ValueError("inconsistent classification table")


def counts(before, after, pool):
    a, b = before & pool, after & pool
    return {
        "n": len(pool),
        "old": len(a),
        "new": len(b),
        "both": len(a & b),
        "enter": len(b - a),
        "exit": len(a - b),
        "neither": len(pool - (a | b)),
        "net": len(b) - len(a),
    }


def groups(rows):
    yield "all", set(rows)
    for field, values in (
        ("bin_au", RANGES),
        ("stage", ("direct", "filled", "propagated")),
    ):
        for value in values:
            yield value, {i for i, x in rows.items() if x[field] == value}
    yield "omitted", {i for i, x in rows.items() if x["stage"] != "direct"}
    for name in (
        "strict_agis",
        "used_nss",
        "trajectory",
        "changed_id",
        "contract",
        "e_fast",
        "a_fast",
        "e_gap5",
        "a_gap5",
    ):
        s = {i for i, x in rows.items() if x[name] == "1"}
        yield name, s
        yield "not_" + name, set(rows) - s
    # Keep both velocity flags on the same pair, in release order.
    for e, a in product("01", repeat=2):
        yield (
            "fast_" + e + a,
            {i for i, x in rows.items() if x["e_fast"] == e and x["a_fast"] == a},
        )
    yield (
        "new_p_both_gap5",
        {i for i, x in rows.items() if x["gap5_grid"][1::2] == "11"},
    )


def transitions(N, pool):
    # Each tuple is an ordered comparison. Other rows have the same comparison
    # for the two catalogue endpoints, separately for the three old bins.
    for k in (*PREVIOUS, *VARIANCE, "fixed", "diagonal"):
        before, after = label("e", k), label("a", k)
        for group in ("all", *RANGES):
            yield {
                "group": group,
                "before": before,
                "after": after,
                **counts(N[before], N[after], pool[group]),
            }
    for before, after in (
        ("x00", "x07"),
        ("x07", "x63"),
        ("x00", "x56"),
        ("x56", "x63"),
        ("x00", "e_fixed"),
        ("x63", "a_fixed"),
        ("x00", "e_diagonal"),
        ("x63", "a_diagonal"),
        ("x63", "a_float32"),
        ("x63", "a_f1002"),
        ("x63", "a_f1005"),
        ("x00", "e_f1002"),
        ("x00", "e_f1005"),
        ("x00", "a_f130"),
        ("e_f130", "x63"),
        ("e_lo", "a_hi"),
        ("e_hi", "a_lo"),
        ("e_lo", "a_lo"),
        ("e_hi", "a_hi"),
        ("x00", "a_double"),
        ("x00", "a_f150"),
        ("x00", "a_f160"),
        ("x53", "mean53"),
        ("x55", "mean55"),
        ("x61", "mean61"),
        ("x63", "mean63"),
    ):
        groups = (
            ("all", "contract", "not_contract")
            if before in ("x00", "x07") and after in ("x56", "x63")
            else ("all",)
        )
        for group in groups:
            yield {
                "group": group,
                "before": before,
                "after": after,
                **counts(N[before], N[after], pool[group]),
            }


def projections(N, pool):
    for version, tag in (("e", ROOT), ("a", END)):
        for fast, gap in product((0, 1), repeat=2):
            s = (
                pool[("" if fast else "not_") + version + "_fast"]
                & pool[("" if gap else "not_") + version + "_gap5"]
            )
            yield {
                "version": version,
                "fast": fast,
                "gap": gap,
                "n": len(s),
                "excluded": len(N[tag] & s),
                "feasible": len(s - N[tag]),
            }


def patterns(rows, N, pool):
    for bits in product((0, 1), repeat=4):
        part = {
            i
            for i in rows
            if tuple(int(i in N[k]) for k in (ROOT, "x07", "x56", END)) == bits
        }
        yield {
            "old": bits[0],
            "centres_only": bits[1],
            "errors_only": bits[2],
            "new": bits[3],
            "n": len(part),
            "contract": len(part & pool["contract"]),
            "only_old_p_new_error_gap": sum(
                rows[i]["gap5_grid"] == "0010" for i in part
            ),
        }


def parallax(rows, N):
    for mean, diff, err in product((0, 1), repeat=3):
        mask = 53 + 2 * diff + 8 * err
        name = f"x{mask}" if mean == diff else f"mean{mask}"
        big = {i for i in rows if rows[i]["gap5_grid"][diff + 2 * err] == "1"}
        yield {
            "mean": mean,
            "contrast": diff,
            "sigma_p": err,
            "case": name,
            "n": len(rows),
            "large_gap": len(big),
            "excluded": len(N[name]),
            "both": len(big & N[name]),
            "excluded_small_gap": len(N[name] - big),
        }


def reduced(rows, sets):
    """A coordinate is relevant if any edge in that direction changes the verdict."""
    for i, row in rows.items():
        y = [int(i in s) for s in sets]
        if not any(y):
            continue
        active = [
            j for j in range(6) if any(y[m] != y[m ^ (1 << j)] for m in range(64))
        ]
        variables = "".join(CODES[j] for j in active)
        lowmask = sum(1 << j for j in active)
        bits = "".join(str(y[m]) for m in range(64) if m & lowmask == m)
        for m in range(64):
            index = sum(((m >> j) & 1) << k for k, j in enumerate(active))
            require(int(bits[index]) == y[m])
        if y[0] != y[-1]:
            kind = "enter" if y[-1] else "exit"
        else:
            kind = "both" if y[0] else "intermediate"
        yield {
            "row1": i,
            "change": kind,
            "variables": variables,
            "truth": bits,
            "n_excluded": sum(y),
            "old": y[0],
            "centres": y[7],
            "errors": y[56],
            "new": y[63],
            **{
                k: row[k]
                for k in (
                    "stage",
                    "trajectory",
                    "used_nss",
                    "contract",
                    "e_fast",
                    "a_fast",
                    "gap5_grid",
                )
            },
        }


def effects(sets, all_rows):
    edges = {}
    for j, name in enumerate(FACTORS):
        for m in range(64):
            if m & (1 << j):
                continue
            nxt = m + (1 << j)
            w = factorial(m.bit_count()) * factorial(5 - m.bit_count())
            edges[(j, m)] = {
                "factor": name,
                "before": m,
                "after": nxt,
                "paths": w,
                **counts(sets[m], sets[nxt], all_rows),
            }

    paths = Counter()
    for perm in permutations(range(6)):
        m = 0
        net = 0
        for j in perm:
            net += edges[j, m]["net"]
            paths[(j, m)] += 1
            m |= 1 << j
        require(m == 63 and net == len(sets[63]) - len(sets[0]))
    require(all(paths[k] == e["paths"] for k, e in edges.items()))

    summaries = []
    for j, name in enumerate(FACTORS):
        selected = [r for k, r in edges.items() if k[0] == j]
        n = sum(r["paths"] for r in selected)
        require(n == 720 and len(selected) == 32)
        row = {"factor": name, "code": CODES[j], "orders": n}
        for key in ("enter", "exit", "net"):
            total = sum(r["paths"] * r[key] for r in selected)
            row[key + "_sum"] = total
            row[key + "_mean"] = format(total / n, ".9g")
            row[key + "_min"] = min(r[key] for r in selected)
            row[key + "_max"] = max(r[key] for r in selected)
        summaries.append(row)
    require(
        sum(t["net_sum"] for t in summaries) == 720 * (len(sets[63]) - len(sets[0]))
    )
    return edges.values(), summaries


def run(data, out):
    ledger = read(data / "results.csv")
    models = read(data / "models.csv")
    require(tuple(r["label"] for r in models) == NAMES)
    rows = {r["row1"]: r for r in ledger}
    require(
        len(rows) == len(ledger) == 4762
        and all(len(r["states"]) == len(CASES) for r in ledger)
    )
    N = {}
    for j, r in enumerate(models):
        total = Counter(x["states"][j] for x in ledger)
        require(
            all(total[c] == int(r[c]) for c in "ZWN") and not (set(total) - set("ZWN"))
        )
        N[r["label"]] = {i for i, x in rows.items() if x["states"][j] == "N"}
    pool = dict(groups(rows))
    cube = [N[k] for k in NAMES[:64]]
    logic = list(reduced(rows, cube))
    edges, summary = effects(cube, set(rows))
    by_group = [
        {"group": name, **counts(N[ROOT], N[END], s)} for name, s in pool.items()
    ]
    out.mkdir(parents=True, exist_ok=False)
    save(out, "subgroups", by_group)
    save(out, "transitions", transitions(N, pool))
    save(out, "proxies", projections(N, pool))
    save(out, "corners", patterns(rows, N, pool))
    save(out, "parallax", parallax(rows, N))
    save(out, "logic", logic)
    save(out, "edges", edges)
    save(out, "effects", summary)
    print("Main", by_group[0])
    print("Ever, always excluded in cube", len(logic), len(set.intersection(*cube)))
    print(
        "Changed rows",
        Counter(
            (r["change"], r["variables"], r["truth"])
            for r in logic
            if r["change"] in ("enter", "exit")
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    run(a.data, a.out)
