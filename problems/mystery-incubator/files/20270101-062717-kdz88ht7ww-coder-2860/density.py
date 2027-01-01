"""Usage: python density.py ../starter_data/ZL3b-n.txt"""
from itertools import permutations
from fractions import Fraction
from bisect import bisect_left
from collections import Counter, defaultdict
from hashlib import sha256
import csv
import math
from pathlib import Path
import re
import sys

SHA = "bf5b6d4ac1e3a51b1847a9c388318d609020441ccd56984c901c32b09beccafc"

BLOCKS = {"HA1": "ABCDEFG", "BB2": "M", "SB3": "T"}

# Parsing and strict sheet selection adapted from ../bundle517/perm.py.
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


def vector(words):
    return Counter(pair for w in words for pair in zip("^" + w, w + "$"))


PARTS = ("initial", "final", "internal", "total")


def scores(a, b, counts, words):
    dots = [0, 0, 0]
    for (x, y), n in counts[a].items():
        k = 0 if x == "^" else 1 if y == "$" else 2
        dots[k] += n * counts[b][x, y]
    return tuple(Fraction(d, len(words[a])*len(words[b])) for d in dots + [sum(dots)])


def distribution(matrix):
    n = math.isqrt(len(matrix))
    result = []
    for perm in permutations(range(n)):
        row = tuple(sum(col) for col in zip(*(matrix[i,j] for i,j in enumerate(perm))))
        assert sum(row[:3]) == row[3]
        result.append(row)
    return n, list(zip(*result))


def report(writer, mode, group, data):
    n = sum(size for size, _ in data)
    for k, part in enumerate(PARTS):
        cols = [cols[k] for _, cols in data]
        # Integer comparisons on a common denominator retain every exact tie.
        scale = math.lcm(*(v.denominator for col in cols for v in col))
        vals = [[v.numerator*(scale//v.denominator) for v in col] for col in cols]
        obs = sum(col[0] for col in vals)
        mean = sum(Fraction(sum(col), len(col)) for col in vals)
        halves = [[0], [0]]
        for col in sorted(vals, key=len, reverse=True):
            i = int(len(halves[0]) > len(halves[1]))
            halves[i] = [x+y for x in halves[i] for y in col]
        a,b = halves
        b.sort()
        hits = sum(len(b)-bisect_left(b, obs-x) for x in a)
        total = len(a)*len(b)
        assert 1 <= hits <= total == math.prod(math.factorial(size) for size,_ in data)
        unit = n*scale
        writer.writerow([mode, group, n, part, obs/unit, float(mean/unit),
                         float((obs-mean)/unit), hits, total, hits/total])


def run(path, pairs, results):
    meta, words = read(path)
    pairs.writerow(["sample","block","quire","genuine","orientation","early","late",
                    "n_early","n_late",*PARTS,"denominator","dot_initial","dot_final","dot_internal"])
    results.writerow(["sample","group","sheets","feature","D","mean","excess","hits","assignments","p"])
    for mode in ("nonadjacent","full"):
        pool = {}
        for block in BLOCKS:
            groups, texts = select(meta, words, block, True, mode=="nonadjacent")
            counts = {(i,s):vector(words[i,s]) for i in texts for s in "rv"}
            data = {}
            for q, sheets in groups.items():
                matrix = {}
                for i,(l,_) in enumerate(sheets):
                    for j,(_,r) in enumerate(sheets):
                        cells = []
                        for x,y in ("rv","vr","rr","vv"):
                            a,b = (l,x),(r,y)
                            row = scores(a,b,counts,words)
                            cells.append(row)
                            m,n = len(words[a]),len(words[b])
                            pairs.writerow([mode,block,q,int(i==j),x+y,f"f{l}{x}",f"f{r}{y}",
                                            m,n,*map(float,row),m*n,*(v*m*n for v in row[:3])])
                        matrix[i,j] = tuple((rv+vr-rr-vv)/2 for rv,vr,rr,vv in zip(*cells))
                data[q] = distribution(matrix)
            report(results, mode, block, list(data.values()))
            pool.update(data)
        report(results, mode, "pooled", list(pool.values()))
        if mode == "nonadjacent":
            for q in pool:
                report(results, mode, "omit_"+q, [v for key,v in pool.items() if key!=q])


if __name__ == "__main__":
    with open("page_pairs.csv","w",newline="") as p, open("density.csv","w",newline="") as r:
        run(sys.argv[1], csv.writer(p), csv.writer(r))

