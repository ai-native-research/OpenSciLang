"""Rebuild tabulations using only the distributed derived files and the standard library.
Usage: python3 -B summary.py DIRECTORY > local-report.txt
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import csv
import sys
from pathlib import Path

BAD = set("FMDS")


def load(folder, name):
    with (folder / (name + ".csv")).open(newline="", encoding="ascii") as f:
        return list(csv.DictReader(f))


def index(d):
    z = {t["row1"]: t for t in d}
    if len(d) != len(z):
        raise ValueError("duplicate")
    return z


def ids(rows, k, v="1"):
    return {j for j, r in rows.items() if r[k] == v}


def no(rows, k):
    return {j for j, r in rows.items() if r[k] in BAD}


def overlap(x, y):
    return len(x), len(x & y), len(x - y), len(y - x), len(y)


def show(group, list_of_pairs):
    print(group, *[k for k, _ in list_of_pairs])

    def put(label, sub):
        print(label, *[len(sub & keys) for _, keys in list_of_pairs])

    return put


def main(folder):
    old, agis, detail, info, repeat = [
        index(load(folder, k))
        for k in ("decisions", "agis_rv", "differential", "information", "both_releases")
    ]
    shared = set(repeat)
    all_rows = set(old)
    both = set(detail)
    nil, one, two = [ids(old, "n4", i) for i in "012"]
    fast = ids(old, "old_fast")
    extra = ids(info, "EDR3", "out")
    forced = ids(info, "EDR3", "forced")
    if not (
        len(old) == 4762
        and set(old) == set(agis)
        and both == two == set(info)
        and shared == ids(old, "n3", "2")
        and extra == ids(info, "AGIS", "out")
        and forced == ids(info, "AGIS", "forced")
        and extra == ids(detail, "beyond3")
    ):
        raise ValueError("unmatched groups")
    bins = [(k, ids(old, "bin_au", k)) for k in ("250-500", "500-1000", "1000-1500")]
    print("Fixed EDR3 bins. RV source for main: DR4 gaia_source.")
    for name, d in (("EDR3", old), ("AGIS", agis)):
        cap, main = ids(d, "cap50"), no(d, "main")
        print("\n" + name)
        cols = [
            ("N", all_rows),
            ("none", nil),
            ("one", one),
            ("both", two),
            ("free", ids(d, "free")),
            ("V50", cap),
            ("V50+diff", cap | extra),
            ("remove", cap - main),
            ("add", main - cap),
            ("joint", cap & main),
            ("one_suffices", ids(d, "reason", "one")),
            ("main", main),
        ]
        put = show("group", cols)
        for k, u in bins + [
            ("all", all_rows),
            ("fast_old", fast),
            ("cap50", cap),
            ("n0", nil),
            ("n1", one),
            ("n2", two),
            ("beyond", extra),
            ("forced", forced),
        ]:
            put(k, u)
        print("removed IDs", *sorted(cap - main, key=int))
        print("already excluded at V50 among 41", *sorted(extra & cap, key=int))
        print("model N excluded excluded_n0 excluded_n1 excluded_n2 lost_vs_main gained_vs_main")
        for k in (
            "main",
            "left",
            "right",
            "delta",
            "rho0",
            "rho1",
            "point",
            "e1",
            "e3",
            "e5",
            "e5b",
            "b1",
            "single",
            "centre",
            "error",
            "drop_bad",
            "all_gamma",
            "cap1000_rv",
            "dr3",
        ):
            if k in next(iter(d.values())):
                subset = shared if k == "dr3" else all_rows
                z = ids(d, k) if k == "cap1000_rv" else no(d, k)
                print(
                    k,
                    len(subset),
                    len(z),
                    len(z & nil),
                    len(z & one),
                    len(z & two),
                    len((main & subset) - z),
                    len(z - main),
                )
    print("\nEDR3 to AGIS: baseline both removed added final")
    for k in ("free", "cap50", "V50+diff", "main"):

        def group(d, key=k):
            return (
                ids(d, "cap50") | extra
                if key == "V50+diff"
                else no(d, key)
                if key == "main"
                else ids(d, key)
            )

        print(k, *overlap(group(old), group(agis)))
    present = [(k, ids(info, "EDR3", k)) for k in ("cover", "cancel", "forced", "out")]
    put = show(
        "\ncoverage",
        [
            ("both", two),
            *present,
            ("wide3", ids(detail, "wide3")),
            ("wide5", ids(detail, "wide5")),
            ("wide5big", ids(detail, "wide5big")),
            ("paired", shared),
        ],
    )
    for k, u in bins + [("all", two), ("fast_old", fast), ("V50", ids(old, "cap50")), ("beyond", extra)]:
        put(k, u)
    for k in (
        "stage",
        "faint",
        "score",
        "deblend",
        "variable",
        "methods",
        "astro_nss",
        "both_single",
        "errors_lt3",
    ):
        pool = old if k == "stage" else detail
        for t in sorted({r[k] for r in pool.values()}):
            put(k + "=" + t, ids(pool, k, t))
    clean = (
        two
        & ids(detail, "faint", "0")
        & ids(detail, "score", "low")
        & ids(detail, "deblend", "0")
        & ids(detail, "astro_nss", "0")
        & ids(detail, "both_single", "1")
    ) - ids(detail, "variable", "yes")
    put("combined_screen", clean)
    put("combined_screen_complete", clean & ids(detail, "variable", "no"))
    for t in "012":
        put("n3=" + t, ids(old, "n3", t))
    print("N3==0/1/2 among 41", *[len(ids(old, "n3", k) & extra) for k in "012"])
    alts = load(folder, "alternatives")
    print("\nsource entries distinct_stars distinct_pairs adopted disjoint adopted_both")
    for typ in ("NSS", "LIA", "any"):
        t = [r for r in alts if typ == "any" or r["source"] == typ]
        print(
            typ,
            len(t),
            len({(r["row1"], r["star"]) for r in t}),
            len({r["row1"] for r in t}),
            sum(r["adopted"] == "1" for r in t),
            sum(float(r["overlap_gap"]) > 0 for r in t),
            sum(r["adopted"] == "1" and r["both"] == "1" for r in t),
        )
    stars = load(folder, "same_star")
    print("\nstars N gap3 gap5 gap3_after_motion gap5_after_motion")
    for key in ("any", "same", "both_ccf"):
        pool = [r for r in stars if key == "any" or r[key] == "1"]
        print(
            key,
            len(pool),
            *[
                sum(float(t["residual" + k]) > (0 if m == 0 else float(t["motion"])) for t in pool)
                for m in (0, 1)
                for k in ("3", "5")
            ],
        )
    conflicts = [(k, ids(repeat, k)) for k in ("conflict3", "conflict5", "big3", "big5")]
    D3 = ids(repeat, "dr3", "D")
    D4 = ids(repeat, "main", "D")
    Ds = ids(repeat, "single", "D")
    put = show(
        "\npair_contrasts",
        [
            ("N", shared),
            *conflicts,
            ("D3", D3),
            ("D4", D4),
            ("D3&D4", D3 & D4),
            ("D_single", Ds),
            ("D3&D_single", D3 & Ds),
        ],
    )
    for k, u in [
        ("both_releases", shared),
        ("same_method", ids(repeat, "matched_methods")),
        ("both_ccf", ids(repeat, "both_ccf")),
        ("sign_flip", ids(repeat, "sign_flip")),
        ("D3&D4", D3 & D4),
        ("conflict3", ids(repeat, "conflict3")),
        ("screen", clean),
    ]:
        put(k, u)
    print("D3&D4 IDs", *sorted(D3 & D4, key=int))
    print(
        "all exclusions, including baseline: DR3, DR4 main, DR4 single",
        *[len(no(repeat, k)) for k in ["dr3", "main", "single"]],
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
