"""Run with one positional ATF file argument. Python 3.8+."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import product, permutations
from pathlib import Path
import re

DIGEST = "43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2"
TARGET = "P009048"
RINGS = ("|M351+X|", "M352~h")
DIAMONDS = ("M222", "M223")
FORMS = RINGS + DIAMONDS + ("|M327+M365|", "M327#", "|M327+M348|", "M327")
ROLES = "CDW"


def corpus(path):
    raw = Path(path).read_bytes()
    if sha256(raw).hexdigest() != DIGEST:
        raise ValueError("ATF SHA256 mismatch")
    records = {}
    for block in re.split(rb"(?m)^&", raw)[1:]:
        pid = block.split(None, 1)[0]
        if not re.fullmatch(rb"P[0-9]{6}", pid):
            raise ValueError("Unexpected identifier")
        bucket = int(sha256(pid).hexdigest()[:8], 16) % 100
        if bucket > 64 or pid in (b"P008212", b"P009204"):
            continue
        key = pid.decode("ascii")
        if key in records:
            raise ValueError("Duplicate " + key)
        obv = block.decode().partition("@obverse")[2].partition("@reverse")[0]
        records[key] = [(int(i), tuple(label.split())) for i, label in
                        re.findall(r"(?m)^([0-9]+)\.[ \t]+([^,\r\n]*),", obv)]
    return records


def shape(label):
    if not label:
        return "_"
    if label == ("[...]",):
        return "?"
    if label[-1] == "M354":
        return "W"
    if label[0] in RINGS:
        return "C"
    if label[0] in DIAMONDS:
        return "D"
    raise ValueError(label)


def periods(seq):
    # First unequal pair is a certificate against each failed shift.
    return {p: next(((i+1, i+p+1) for i in range(len(seq)-p)
                     if seq[i] != seq[i+p]), None)
            for p in range(1, len(seq)+1)}


def least(seq):
    return next(p for p, witness in periods(seq).items() if witness is None)


def alternatives(rows):
    chars = {i: shape(h) for i, h in rows}
    print("entries", " ".join(str(i)+c for i,c in chars.items()))
    for blanks, y in product((False, True), ("", "?", *ROLES)):
        for x in ROLES:
            w = "".join(x if i == 7 else y if i == 5 else c
                        for i,c in chars.items() if blanks or c != "_")
            print("blank", blanks, "o5", y or "-", "o7", x, w, least(w))
    clean = [(i,h) for i,h in rows if chars[i] in ROLES]
    for name, seq in [
        ("full", [h for i,h in clean]), ("terminal", [h[-1] for i,h in clean]),
        ("first", [h[0] for i,h in clean]),
        ("split rings", ["H" if h[0]=="M352~h" else chars[i] for i,h in clean]),
        ("split diamonds", ["L" if h[0]=="M223" else chars[i] for i,h in clean]),
        ("omit o7", [chars[i] for i,h in clean if i != 7])]:
        print(name, least(seq))
    word = "".join(chars[i] for i,h in clean)
    print("shift: first conflict (compressed positions)", periods(word))
    return word


def parses(w, t):
    if not w:
        yield ()
    for n in (2, 3):
        if len(w) >= n and all(t.index(a) < t.index(b)
                               for a,b in zip(w[:n], w[1:n])):
            for rest in parses(w[n:], t):
                yield (w[:n],) + rest


def compare(rows):
    fine = {i: FORMS.index(h[0]) for i,h in rows if h and i != 5}
    def render(code, x, y=""):
        return "".join(x if i == 7 else y if i == 5 else code[fine[i]]
                       for i,h in rows if h)
    code = "CCDDWWWW"
    masked = render(code, "?")
    print("masked", masked, Counter(a+b for a,b in zip(masked,masked[1:])
                                     if "?" not in a+b))
    for y,x in product(("", *ROLES), ROLES):
        w = render(code,x,y)
        for t in permutations(ROLES):
            for parts in parses(w,t):
                print("flex", y or "-", x, "".join(t), "|".join(parts))
    # CDW with optional D and free ends has exactly these legal edges.
    legal = {"CD", "DW", "WC", "CW"}
    narrow, literal, flex = [], [], Counter()
    count = 0
    for assignment in product(ROLES, repeat=len(FORMS)):
        if len(set(assignment)) != 3:
            continue
        count += 1
        code = "".join(assignment)
        for x in ROLES:
            w = render(code,x)
            if all(a+b in legal for a,b in zip(w,w[1:])):
                narrow.append((code,x))
                if x == code[fine[7]]:
                    literal.append((code,x))
            for y in ("", *ROLES):
                s = render(code,x,y)
                if any(a == b for a,b in zip(s,s[1:])):
                    continue
                for parts in parses(s, ROLES):
                    flex[bool(y)] += 1
                    print("map flex", code, y or "-", x, "|".join(parts))
    print("onto", count, "narrow", narrow, "literal", literal, "flex", flex)
    return count, narrow, literal, dict(flex)


def search(data):
    for mode in ("exact", "base", "grouped"):
        windows, rich, hits = Counter(), Counter(), []
        for pid, rows in data.items():
            stream = []
            for i,h in rows:
                if not h:
                    continue
                m = re.match(r"\|?(M[0-9]+)", h[-1])
                if not m:
                    continue
                v = h[-1] if mode == "exact" else m[1]
                if mode == "grouped":
                    v = {"M351":"C","M352":"C","M222":"D","M223":"D",
                         "M354":"W"}.get(v,v)
                stream.append((i,v))
            for p in range(5,11):
                for j in range(len(stream)-2*p+1):
                    windows[p] += 1
                    unit = [v for i,v in stream[j:j+p]]
                    if len(set(unit)) < 3:
                        continue
                    rich[p] += 1
                    if unit == [v for i,v in stream[j+p:j+2*p]]:
                        hits.append((pid,p,j+1,stream[j][0],stream[j+2*p-1][0],unit))
        print(mode, "windows", dict(sorted(windows.items())), "rich", dict(sorted(rich.items())))
        for hit in hits:
            print(mode, hit)
        yield mode, sum(windows.values()), sum(rich.values()), hits


def run():
    parser = argparse.ArgumentParser()
    parser.add_argument("atf")
    data = corpus(parser.parse_args().atf)
    print("SHA256", DIGEST, "eligible", len(data))
    rows = data[TARGET]
    return alternatives(rows), compare(rows), list(search(data))


if __name__ == "__main__":
    run()
