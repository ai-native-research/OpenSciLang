"""Exact whole-leaf reassignment tests on https://www.voynich.nu/data/ZL3b-n.txt
Usage: python leaf_pairs.py ZL3b-n.txt > leaf_pairs.json (Python 3.10+).
Permute intact eligible right leaves within quire. This preserves total
left-right distance but not its distribution. Tests are directional.
"""
from bisect import bisect_left
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import permutations
import json
import math
from pathlib import Path
import re
import sys

SHA = "bf5b6d4ac1e3a51b1847a9c388318d609020441ccd56984c901c32b09beccafc"
SCALE = 10**12
BLOCKS = {"HA1": "ABCDEFG", "BB2": "M", "SB3": "T"}
# Exploratory restrictions, not independent because T is text-derived.
# https://herculeaf.wordpress.com/2019/07/19/type-token-ratio-iii-b/
# https://www.voynich.nu/extra/lang.html
SUBSET = {"M": {75,78,81,84}, "T": {103,107,108,111,112,116}}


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


def select(meta, words, block, strict, drop_center):
    sheets, positions, groups, texts = defaultdict(list), defaultdict(list), {}, {}
    for (leaf, side), tag in meta.items():
        q = tag["Q"]
        if q not in BLOCKS[block] or side != "r":
            continue
        positions[q].append(leaf)
        eligible = []
        for face in "rv":
            info = meta[leaf, face]
            assert (q, tag["B"]) == (info["Q"], info["B"])
            tokens = words[leaf, face]
            if "".join(info.get(k, "") for k in "ILH") == block and len(tokens) >= 20:
                eligible.append(tokens)
        if len(eligible) >= (2 if strict else 1):
            texts[leaf] = sum(eligible, [])
            sheets[q, tag["B"]].append(leaf)
    for q, order in positions.items():
        pairs = sorted(tuple(ls) for (quire, b), ls in sheets.items()
                       if q == quire and len(ls) == 2 and
                       (not drop_center or order.index(ls[1]) > order.index(ls[0]) + 1))
        if len(pairs) >= 2:
            assert max(i for i, j in pairs) < min(j for i, j in pairs)
            groups[q] = pairs
    return groups, {leaf: texts[leaf] for g in groups.values() for p in g for leaf in p}


def vectors(texts, metric):
    df = Counter(w for seq in texts.values() for w in set(seq))
    out = {}
    for leaf, seq in texts.items():
        if metric == "char2":
            c = Counter(pair for w in seq for pair in zip("^" + w, w + "$"))
        else:
            c = {w: (1 + math.log(n)) * math.log((1 + len(texts)) / (1 + df[w]))
                 for w, n in Counter(seq).items()}
        norm = math.sqrt(math.fsum(x*x for x in c.values()))
        out[leaf] = {k: x/norm for k, x in c.items()}
    return out

def totals(pairs, vec, subset=None):
    """Identity first. Integer scores retain ties during summation."""
    scores = [[round(SCALE * math.fsum(x * vec[b].get(k, 0) for k, x in vec[a].items()))
               for _, b in pairs] for a, _ in pairs]
    labels = [a in subset for a, b in pairs] if subset else []
    if subset:
        assert labels == [b in subset for a, b in pairs]
    sums = [sum(row[j] for row, j in zip(scores, perm))
            for perm in permutations(range(len(pairs)))
            if not labels or labels == [labels[j] for j in perm]]
    return len(pairs), sums


def exact(groups):
    """Exact upper tail by splitting the product space into two sum lists."""
    n = sum(size for size, g in groups)
    obs = sum(g[0] for size, g in groups)
    avg = sum(sum(g)/len(g) for size, g in groups)
    halves = [[0], [0]]
    for g in sorted((v for _, v in groups), key=len, reverse=True):
        i = int(len(halves[0]) > len(halves[1]))
        halves[i] = [x+y for x in halves[i] for y in g]
    a, b = halves
    b.sort()
    size = len(a)*len(b)
    hits = sum(len(b)-bisect_left(b, obs-x) for x in a)
    return dict(pairs=n, observed=obs/(SCALE*n), null_mean=avg/(SCALE*n),
                delta=(obs-avg)/(SCALE*n), hits=hits, assignments=size, p=hits/size)


def main(path):
    meta, words = read(path)
    out = {}
    for mode, strict, drop in [("complete", True, False), ("complete_noncentral", True, True),
                               ("partial_allowed", False, False), ("restricted_partial", False, False)]:
        report = out[mode] = {}
        pool = defaultdict(list)
        for block in BLOCKS:
            groups, texts = select(meta, words, block, strict, drop)
            entry = report[block] = dict(leaves=groups, tokens=sum(map(len, texts.values())))
            for metric in ("char2", "tfidf"):
                vec = vectors(texts, metric)
                sums = {q: totals(g, vec, SUBSET.get(q) if mode.startswith("restricted") else None)
                        for q, g in groups.items()}
                pool[metric].extend(sums.values())
                entry[metric] = exact(list(sums.values()))
                entry[metric]["by_quire"] = {q: exact([g]) for q, g in sums.items()}
        report["pooled"] = {k: exact(gs) for k, gs in pool.items()}
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main(sys.argv[1])
