"""Replay the retrospective CDLI amount comparison with Python 3.9+."""
import argparse
import hashlib
import re
from collections import Counter, defaultdict, deque
from pathlib import Path
from typing import NamedTuple

DIGEST = "43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2"
A, MARKED, C = "3(N39B)", "3(N39B@c)", "1(N30C) 1(N30D)"
TARGET = (A, A, C)
FIRST, SECOND = "P008991", "P009155"
FOCUS = {FIRST, SECOND}


class Row(NamedTuple):
    pid: str
    face: str
    number: str
    label: str
    amount: str
    raw: str

    @property
    def location(self):
        return self.pid + self.face[0] + self.number


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def parse(data):
    # Filter at record boundaries before decoding any transliteration.
    seen = set()
    pid = None
    section = 0
    for source in data.splitlines():
        if source.startswith(b"&"):
            key = source[1:].split()[0].decode("ascii")
            bucket = int(hashlib.sha256(key.encode("ascii")).hexdigest()[:8], 16) % 100
            pid = None
            if bucket <= 64 and key not in {"P008212", "P009204"}:
                require(key not in seen, "Duplicate record " + key)
                seen.add(key)
                pid, face = key, "unknown"
                section += 1
            continue
        if pid is None:
            continue
        raw = source.decode("utf-8")
        line = raw.strip()
        if line.startswith(("@", "$")):
            section += 1
            if line.startswith("@") and not line.startswith("@column"):
                face = line.split()[0][1:]
            continue
        match = re.match(r"([0-9]+'?)\.(.*)", line)
        if match:
            number, body = match.groups()
            label, _, amount = body.partition(",")
            yield section, Row(pid, face, number, label.strip(),
                               " ".join(amount.split()), raw)
    require(len(seen) == 1016, "Unexpected sample size")


def collect(data):
    # Keep rows with missing amounts in the sequence so they block matches.
    windows = {1: [], 2: [], 3: []}
    recent = deque(maxlen=3)
    previous = None
    for section, row in parse(data):

        if previous != section:
            recent.clear()
        recent.append(row)
        previous = section
        for size in range(1, len(recent) + 1):
            windows[size].append(tuple(recent)[-size:])
    return windows


def pattern(window):
    return tuple(A if r.amount == MARKED else r.amount for r in window)


def numeric(window):
    return all(r.amount and all(re.fullmatch(r"[0-9]+\(N[^)]+\)", token)
                                for token in r.amount.split()) for r in window)


def main(path):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != DIGEST:
        raise SystemExit("Expected CDLI ATF SHA-256 " + DIGEST)
    all_faces = collect(data)
    ob = {k: [w for w in group if w[0].face == "obverse"]
          for k, group in all_faces.items()}
    rows = [r for r, in all_faces[1]]
    front = [r for r, in ob[1]]
    mixed = [r for r in rows if "(N51)" in r.amount and "(N01)" in r.amount]
    tagged = [r for r in rows if "M036" in r.label and "(N51)" in r.amount]
    variants = [r for r in rows if re.search(r"\bM297~d\b", r.label)]
    triples = ob[3]
    pairs = ob[2]
    counts = [Counter(map(pattern, ob[n])) for n in (1, 2, 3)]
    singles, doubles, threes = counts
    require([len(ob[n]) for n in ob] == [6336, 4555, 3233], "Window totals")
    require([sum(map(numeric, ob[n])) for n in ob] == [3551, 1960, 1166], "Numeric totals")
    require((singles[A,], singles[C,]) == (43, 7), "Singletons")
    require((doubles[A,A], doubles[A,C], doubles[C,A]) == (3, 2, 0), "Pairs")
    require(sum(numeric(w) and len(set(pattern(w))) == 1 for w in pairs) == 615,
            "Equal pairs")
    require(threes[A,C,A] == threes[C,A,A] == 0, "Reordered amounts")
    require(not any(sum(a != b for a, b in zip(pattern(w), TARGET)) == 1
                    for w in triples), "One differing amount")
    hits = [w for w in triples if pattern(w) == TARGET]
    strict = [w for w in triples if tuple(r.amount for r in w) == TARGET]
    require(len(strict) == 1 and strict[0][0].pid == FIRST, "Literal match")
    require([[r.location for r in w] for w in hits] ==
            [[FIRST + "o" + str(i) for i in (8, 9, 10)],
             [SECOND + "o" + str(i) for i in (5, 6, 7)]], "Normalized matches")
    require(hits[1][1].amount == MARKED, "Marked position")

    # Sensitivity to the later, stricter numbering rule.
    consecutive = [w for w in triples if all(
        int(y.number.rstrip("'")) == int(x.number.rstrip("'")) + 1
        for x, y in zip(w, w[1:]))]
    require((len(consecutive), sum(map(numeric, consecutive))) == (2969, 1077)
            and all(w in consecutive for w in hits), "Numbering check")
    inventory = defaultdict(Counter)
    for r in rows:
        inventory[r.pid].update(pattern((r,)))
    require({p for p, c in inventory.items() if c[A] >= 2 and c[C]} == FOCUS,
            "Unordered object inventory")

    def size(group):
        return len(group), len({r.pid for r in group})

    require(size([r for r in front if "M036" in r.label]) == (158, 89), "M036")
    require(size([r for r in front if "(N51)" in r.amount]) == (25, 10), "N51")
    require(size(mixed) == (15, 7) and
            size([r for r in mixed if r.face == "obverse"]) == (12, 6), "Mixed counts")
    require([r.location for r in tagged] == ["P008715o3", FIRST+"o4", SECOND+"o4"],
            "M036 with N51")
    fourth = [r for r in mixed if r.face == "obverse" and r.number == "4"]
    require(fourth == [r for r in tagged if r in mixed] and
            {r.pid: r.amount for r in fourth} ==
            {FIRST: "2(N51) 3(N01)", SECOND: "1(N51) 3(N01)"}, "Fourth lines")
    require([r.location for r in variants] == [
        "P008365o2", "P008365o5'", "P008569o1'", "P008694o2", "P008694r1",
        "P008887o2", FIRST+"o8", "P009007r1", SECOND+"r1"], "M297~d positions")
    control = [w for w in pairs if pattern(w) == (A, A) and w[0].pid not in FOCUS]
    require(len(control) == 1 and control[0][0].location == "P008156o4", "AA control")
    evidence = set(tagged + variants + list(control[0]))
    for window in hits:
        evidence.update(window)
    for r in rows:
        if r in evidence:
            print(r.pid, "@" + r.face, r.raw)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atf", type=Path)
    main(parser.parse_args().atf)
