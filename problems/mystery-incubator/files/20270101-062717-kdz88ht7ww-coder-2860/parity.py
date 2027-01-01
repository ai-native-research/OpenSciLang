"""Usage: python parity.py ZL3b-n.txt"""
from itertools import permutations
from fractions import Fraction
from bisect import bisect_left
from collections import Counter, defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import sys

SHA = "bf5b6d4ac1e3a51b1847a9c388318d609020441ccd56984c901c32b09beccafc"
SCALE = 10**12
BLOCKS = {"HA1": "ABCDEFG", "BB2": "M", "SB3": "T"}

# Parsing and statistics adapted from ../perm517/perm.py.
def read(path):
    data = Path(path).read_bytes()
    if sha256(data).hexdigest() != SHA:
        raise ValueError("Unexpected transcription SHA-256")
    meta, words = {}, defaultdict(list)
    for row in data.decode("utf-8").splitlines():
        header = re.match(r"<f(\d+)([rv])>", row)
        if header:
            meta[int(header[1]), header[2]] = dict(re.findall(r"\$([A-Z])=([^\s>]+)", row))
        line = re.match(r"<f(\d+)([rv])\.\d+,.P[^>]*>\s+(.*)", row)
        if line:
            clean = re.sub(r"<![^>]*>", "", line[3])
            clean = re.sub(r"\[([^\]]*)\]", lambda m: m[1].split(":")[0], clean)
            for field in re.split(r"<[^>]+>|[., ]+", clean):
                token = re.sub("[^a-z]", "", field)
                if token:
                    words[int(line[1]), line[2]].append(token)
    return meta, words


# Inclusive original folio ranges, including absent folios.
RANGES = {q: (8*i+1, 8*i+8) for i, q in enumerate("ABCDEFG")}
RANGES.update(M=(75, 84), T=(103, 116))


def select(meta, words, block, drop_center):
    groups = defaultdict(list)
    for q in BLOCKS[block]:
        lo, hi = RANGES[q]
        order = [i for (i, side), tag in meta.items() if side == "r" and tag["Q"] == q]
        assert order == sorted(order)
        eligible = set()
        for i in order:
            depth = 1 + min(i-lo, hi-i)
            for side in "rv":
                tag = meta[i, side]
                if depth < 1 or tag["Q"] != q or int(tag["B"]) != depth:
                    raise ValueError(f"Collation mismatch at f{i}{side}")
            if all("".join(meta[i,s].get(k, "") for k in "ILH") == block
                   and len(words[i,s]) >= 20 for s in "rv"):
                eligible.add(i)
        for i in order:
            j = lo + hi - i
            if i >= j or not {i, j} <= eligible:
                continue
            if drop_center and order.index(j) == order.index(i)+1:
                continue
            depth = i-lo+1
            parity = "odd" if depth % 2 else "even"
            groups[q, parity].append((i, j))
    return {key: pairs for key, pairs in groups.items() if len(pairs) >= 2}


def vector(words):
    return Counter(pair for w in words for pair in zip("^" + w, w + "$"))


def cosine(a, b):
    dot = sum(x * b[k] for k, x in a.items())
    norm = math.sqrt(sum(x*x for x in a.values()) * sum(x*x for x in b.values()))
    return round(SCALE * dot / norm)


def middle20(tokens):
    return [tokens[(2*k+1)*len(tokens)//40] for k in range(20)]


def length_score(a, b):
    return -round(SCALE * abs(math.log(a / b)))


def totals(pairs, features, score):
    # Twice each component in scaled units, with identity first.
    def cell(i, j):
        rv, vr, rr, vv = (score(features[i, x], features[j, y])
                          for x, y in ("rv", "vr", "rr", "vv"))
        return (rv+vr-rr-vv, rv+vr, rr+vv, 2*rv, 2*vr, 2*rr, 2*vv)

    matrix = [[cell(i, j) for _, j in pairs] for i, _ in pairs]
    rows = []
    for perm in permutations(range(len(pairs))):
        cells = [row[j] for row, j in zip(matrix, perm)]
        rows.append(tuple(map(sum, zip(*cells))))
    return len(pairs), list(zip(*rows))


def exact(groups):
    n = sum(size for size, columns in groups)
    result = dict(sheets=n)
    for k, name in enumerate(("delta", "same", "opposite", "rv", "vr", "rr", "vv")):
        values = [columns[k] for _, columns in groups]
        obs = sum(g[0] for g in values)
        mean = sum(Fraction(sum(g), len(g)) for g in values)
        denom = 2*SCALE*n
        result[name] = dict(genuine=obs/denom, assignment_mean=float(mean/denom),
                            excess=float((obs-mean)/denom))
        if k == 0:
            # Count all products, including multiplicities at tied scores.
            halves = [[0], [0]]
            for g in sorted(values, key=len, reverse=True):
                i = int(len(halves[0]) > len(halves[1]))
                halves[i] = [x+y for x in halves[i] for y in g]
            a, b = halves
            b.sort()
            hits = sum(len(b)-bisect_left(b, obs-x) for x in a)
            total = len(a)*len(b)
            assert total == math.prod(math.factorial(size) for size, _ in groups)
            result.update(upper_hits=hits, assignments=total, p_upper=hits/total)
    return result


def run(path):
    meta, words = read(path)
    out = dict(sha256=SHA, scale=SCALE, original_ranges=RANGES)
    for mode in ("all", "nonadjacent"):
        sheets = {b: select(meta, words, b, mode == "nonadjacent") for b in BLOCKS}
        entry = out[mode] = dict(sheets={
            b: {q+"_"+p: [dict(left=i, right=j, depth=i-RANGES[q][0]+1)
                          for i,j in pairs] for (q,p), pairs in groups.items()}
            for b,groups in sheets.items()})
        sides = {(i,s): words[i,s] for groups in sheets.values() for pairs in groups.values()
                 for pair in pairs for i in pair for s in "rv"}
        for metric, transform, score in (
                ("char2", vector, cosine),
                ("length", len, length_score),
                ("char2_20", lambda w: vector(middle20(w)), cosine)):
            features = {k: transform(v) for k,v in sides.items()}
            report = entry[metric] = {}
            pool = {}
            for block, groups in sheets.items():
                data = {q: totals(pairs, features, score) for q,pairs in groups.items()}
                report[block] = exact(list(data.values()))
                pool.update(data)
            report["pooled"] = exact(list(pool.values()))
            for parity in ("even", "odd"):
                subset = [g for (_,p),g in pool.items() if p == parity]
                report[parity] = exact(subset) if subset else None
            report["leave_one_quire_out"] = {
                q: exact([g for (other,_),g in pool.items() if other != q])
                for q in sorted({key[0] for key in pool})}
    return out


if __name__ == "__main__":
    data = run(sys.argv[1])
    Path("parity.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
