"""Offline audit. Data adapted from Rekdahl et al. (2018), CC BY 4.0.
See the accompanying research record for sources. Run python proof.py with Python 3.8+.
"""
import csv
import hashlib
import re
from collections import Counter, namedtuple
from itertools import combinations, groupby, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
Song = namedtuple("Song", "id page year site recording song themes")
FOCUS = ("7s", "24", "25")
# Table 2, 2004 shared labels, Gabon then Madagascar. Preserve unit suffixes.
MEDIANS = {
    "6": ("m mm mm mm", "ti m-dm m-dm m-dm m-dm"),
    "7s": ("mm sq sq", "mm sq sq"),
    "23": ("m m dcr dcr sqk sqk sqk", "m m dcr mcr sqk(tn)"),
    "24": ("m am-mcr w am-mcr w am-mcr w am-mcr",
           "m gr-w am gr-w am-mcr w am-mcr w am-mcr w"),
    "25": ("dti dti c c c c", "dti dti c c c c"),
}


def load():
    data = (HERE / "songs.csv").read_text(encoding="ascii")
    assert hashlib.sha256(data.encode()).hexdigest() == (
        "7c293b4d74026781c71f1f24eae534840f7d675dbb50d54b422df573b0d18d99")
    rows = [Song(*fields, tuple(seq.split()))
            for *fields, seq in list(csv.reader(data.splitlines()))[1:]]
    assert len(rows) == len({r.id for r in rows}) == 162
    # Digest of the separate visual transcription, in printed order.
    lines = []
    for r in rows:
        if r.year == "2004":
            projection = " ".join(x for x in r.themes if x in FOCUS)
            lines.append("|".join([r.page, r.site + "A", r.recording, r.song,
                                   " ".join(r.themes), projection]) + "\n")
    assert len(lines) == 29 and hashlib.sha256("".join(lines).encode()).hexdigest() == (
        "9a5f80d7ebcbf61c17aeb44688d268c9afe4afc33d15b6ebd2d6da78baef90ad")
    return rows


def collapse(word):
    w = tuple(k for k, _ in groupby(word))
    return w[:-1] if len(w) > 1 and w[0] == w[-1] else w


def sign(word, abc):
    w = tuple(x for x in word if x in abc)
    if len(w) != 3 or len(set(w)) != 3:
        return "."
    return "+" if w[(w.index(abc[0]) + 1) % 3] == abc[1] else "-"


def profile(rows, abc):
    counts = Counter()
    by_rec = {}
    for r in rows:
        s = sign(r.themes, abc)
        counts[s] += 1
        seen = by_rec.setdefault(r.recording, set())
        if s != ".":
            seen.add(s)
    sets = list(by_rec.values())
    summary = "/".join(str(sets.count(k)) for k in [{"+"}, {"-"}, {"+", "-"}, set()])
    return (counts["+"], counts["-"], summary), list(filter(bool, sets))


def scan(rows):
    for year in sorted({r.year for r in rows}):
        g, m = [[r for r in rows if r.year == year and r.site == s] for s in "GM"]
        common = {x for r in g for x in r.themes} & {x for r in m for x in r.themes}
        labels = sorted(common, key=lambda x: (int(re.match(r"\d+", x)[0]), x))
        for abc in combinations(labels, 3):
            gc, gs = profile(g, abc)
            mc, ms = profile(m, abc)
            rev = gc[0]*mc[1] + gc[1]*mc[0]
            total = sum(gc[:2])*sum(mc[:2])
            status = ("unsupported" if not total else "opposite" if rev == total
                      else "mixed" if rev else "same")
            pairs = Counter()
            for a, b in product(gs, ms):
                outcomes = {x == y for x, y in product(a, b)}
                pairs["both" if len(outcomes) == 2 else "same" if True in outcomes
                      else "opposite"] += 1
            yield (year, ",".join(abc), *gc, *mc, rev, total, status, len(gs), len(ms),
                   pairs["same"], pairs["opposite"], pairs["both"], len(gs)*len(ms))


def fits(circle, word):
    for i in range(len(circle)):
        remaining = iter(circle[i:] + circle[:i])
        # Membership consumes through the first match, leaving the longest suffix.
        if all(x in remaining for x in word):
            return True
    return False


def insertions(circle, label):
    for i in range(1, len(circle) + 1):
        yield circle[:i] + (label,) + circle[i:]


def solve(rows, split=()):
    words = {tuple(x + "M" if r.site == "M" and x in split else x
                   for x in r.themes) for r in rows}
    base, = [w for w in words if len(w) == 7]
    labels = set().union(*words)
    assert len(set(base)) == 7
    # Keep the original first slot fixed. Insert each missing label in every gap.
    candidates = {base}
    for x in sorted(labels - set(base)):
        candidates = {t for c in candidates for t in insertions(c, x)}
    valid = {t for t in candidates if all(fits(t, w) for w in words)}
    if split:
        return sorted(valid)
    assert labels == set(base) and not valid
    # Canonicalize rotations, including indistinguishable adjacent copies.
    extra = {min(t[i:] + t[:i] for i in range(8))
             for x in base for t in insertions(base, x)}
    return sorted(t[t.index("7s"):] + t[:t.index("7s")] for t in extra
                  if all(fits(t, w) for w in words))


def audit_2004(rows):
    records = sorted({(r.site, int(r.recording)) for r in rows})
    witnesses = solve(rows)
    assert len(witnesses) == 3 and len(records) == 7
    print("2004 one lap: 7 slots impossible. All 8-slot circles:")
    for t in witnesses:
        print(" ", *t)
    print("Recording | + - excluded | after omission: reversed/eligible, 8-slot count")
    for site, number in records:
        block = [r for r in rows if (r.site, int(r.recording)) == (site, number)]
        c = Counter(sign(r.themes, FOCUS) for r in block)
        rest = [r for r in rows if r not in block]
        result, = [a for a in scan(rest) if a[1] == ",".join(FOCUS)]
        remaining = solve(rest)
        assert result[10] == "opposite" and remaining == witnesses
        print(site + str(number), *(c[x] for x in "+-."), f"{result[8]}/{result[9]}", len(remaining))
    g, m = [{x for r in rows if r.site == s for x in r.themes} for s in "GM"]
    assert g & m == MEDIANS.keys()
    different = [x for x, (a, b) in MEDIANS.items() if a != b]
    print("Site splits | unique-label circle count | first witness if any")
    for split in [[x] for x in MEDIANS] + [different]:
        circles = solve(rows, split)
        assert bool(circles) == bool({"24", "25"} & set(split))
        print(",".join(split), len(circles), *(circles[0] if circles else ()))


def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable checks.")
    rows = load()
    results = list(scan(rows))
    collapsed = [r._replace(themes=collapse(r.themes)) for r in rows]
    assert [r.id for r in rows if collapse(r.themes) != r.themes] == ["2.43"]
    assert results == list(scan(collapsed))
    counts = Counter(a[10] for a in results)
    assert counts == dict(same=23, mixed=8, opposite=4, unsupported=13)
    with (HERE / "triples.tsv").open("w", newline="", encoding="ascii") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(("year ABC Gplus Gminus Gprofile Mplus Mminus Mprofile "
                      "reversed eligible status Grecs Mrecs same_only opposite_only "
                      "both rec_pairs").split())
        out.writerows(results)
    print("162 rows, 29 visual matches. Raw and collapsed:", dict(counts))
    audit_2004([r for r in rows if r.year == "2004"])


if __name__ == "__main__":
    main()
