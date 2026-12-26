"""Offline interval replay of the EDR3 difference-only conclusions.
Input: distributed summaries and earlier EDR3 sample. No TAP access.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

from collections import Counter
from decimal import Decimal
from pathlib import Path

from audit import B, alt, dot, plus, read, reader, require
from verify_bounds import before, indicator, inputs, travel

HERE = Path(__file__).resolve().parent


def printed(s):
    """Allow one full last-place unit for a ten-significant-digit output."""
    x = Decimal(s)
    require(x.is_finite() and not x.is_zero(), "expected nonzero difference or half-width")
    unit = B(10) ** (x.adjusted() - 9)
    return B(s) + (-unit).union(unit)


def category(t, maximum, d, h):
    x = abs(d) - h
    if x > maximum:
        return "out"
    if x > t and x < maximum:
        return "forced"
    if -x > maximum:
        return "cover"
    require(t < -x < maximum, "uncertain category")
    return "cancel"


def positive(st, cap, d=None, h=None):
    v, g, z, limit, mean, diff = st
    if cap:
        mean = mean.min(B(50)).max(B(-50))
    if d is not None:
        diff = diff.min(d + h).max(d - h)
    y = plus(plus(v, g, mean), z, diff / 2)
    require(dot(y, y) < limit, "witness")


def replay():
    def records(name):
        return read(HERE / (name + ".csv"))

    def rows(name):
        data = records(name)
        index = {t["row1"]: t for t in data}
        require(len(index) == len(data), "duplicate pair")
        return index

    old, info, detail, repeat = map(rows, ("decisions", "information", "differential", "both_releases"))
    seven = {t["row1"]: t for t in records("seven") if t["era"] == "EDR3"}
    witnesses = {
        (t["era"], t["row1"], t["model"]): t
        for t in records("witnesses")
        if t["era"] == "EDR3" and t["model"] in ("free", "cap50")
    }
    counts = Counter()
    for row in alt.read("sample"):
        j = row["row1"]
        a, b = alt.star(row, 1), alt.star(row, 2)
        state = reader(row, a, b, witnesses, "EDR3", j)
        counts["all"] += 1
        what, d, h = "missing", None, None
        if old[j]["n4"] == "2":
            rec = detail[j]
            d, h = printed(rec["delta4"]), printed(rec["half4"])
            c, t, gm, maximum, _, _ = inputs(row, a, b, 5)
            what = category(t, maximum, d, h)
            require(what == info[j]["EDR3"], "classification")
            expected = old[j]["cap50"] == "1" or what == "out"
            require(int(info[j]["EDR3_cap50_delta"]) == int(expected), "controlled difference")
            if what == "forced":
                line = seven.pop(j)
                require(gm < int(line["upper_au"]) * (c * (abs(d) - h - t)) ** 2, "separation")
                before(row, a, b, line)
                positive(state(None, True), True, d, h)
            cap, delta, proj = travel(row, a, b)
            motion = delta + sum(proj)
            for key, k, bias in [("wide3", 3, 1), ("wide5", 5, 1), ("wide5big", 5, 10)]:
                excess = abs(d) - cap - motion - (h - 1) * k / 3 - bias
                require(indicator(excess) == rec[key], key)
                counts[key] += int(excess > 0)
            if j in repeat:
                r = repeat[j]
                change = abs(printed(r["delta3"]) - printed(r["delta4single"]))
                errors = printed(r["half3"]) + printed(r["half4single"]) - 2
                counts["two_releases"] += 1
                for k in (3, 5):
                    x = change - motion - k * errors / 3 - 2
                    key = "conflict" + str(k)
                    require(indicator(x) == r[key], key)
                    counts[key] += int(x > 0)
        counts[what] += 1
        for key, cap in [("free", None), ("cap50", 50)]:
            bad = old[j][key] == "1"
            if bad:
                alt.verify(row, 5, 11, cap, None)
            else:
                st = state(key, ("EDR3", j, key) not in witnesses)
                positive(st, cap)
                # The seven forced cases already had simultaneous witnesses at |mean| <= 50.
                if what in ("cover", "cancel"):
                    positive(st, cap, d, h)
            counts[key] += int(bad)
            counts[key + "_with_delta"] += int(bad or what == "out")
    require(
        counts["all"] == len(old) == 4762
        and len(detail) == len(info) == 2807
        and counts["two_releases"] == len(repeat) == 2257
        and not witnesses
        and not seven,
        "completeness",
    )
    print("Rechecked EDR3 velocity differences, allowing for CSV rounding.")
    print(dict(sorted(counts.items())))


if __name__ == "__main__":
    replay()
