"""Usage: python perm.py ZL3b-n.txt"""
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

# read and select copied from ../replica/leaf_pairs.py for standalone use.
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
    out = dict(sha256=SHA, scale=SCALE)
    for mode in ("all", "nonadjacent"):
        sheets = {b: select(meta, words, b, True, mode=="nonadjacent")[0] for b in BLOCKS}
        entry = out[mode] = dict(sheets=sheets)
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
            report["leave_one_quire_out"] = {
                q: exact([g for other,g in pool.items() if other != q]) for q in pool}
    return out


def notes(out):
    lines = ["""# Right-leaf permutation tests

Run `python perm.py ZL3b-n.txt` to regenerate both files. The SHA-256 check,
strict eligibility and boundary-marked within-token character bigrams follow face.py.
Each side needs at least 20 tokens and matching block tags. Nonadjacent removes
genuine pairs adjacent in surviving quire order before requiring at least two
sheets per quire. The sheet lists in perm.json apply to all three metrics.

Each quire independently permutes intact right leaves across fixed left leaves.
Letters read left then right. Same = (rv + vr)/2, opposite = (rr + vv)/2,
delta = same minus opposite. Each sheet has equal weight. Scores are rounded
to units of 1e-12 before summation. The upper tail counts assignments with
delta at least the genuine delta, including identity and ties. Excess subtracts
the mean over all assignments from the genuine value. Only delta is tested.
Pooled omissions remove one entire quire. Tests overlap and p values are unadjusted.

char2 uses cosine on all tokens. Length uses -abs(log(n_left/n_right)) for
side token counts. char2_20 takes token indices floor((k+0.5)*n/20) for
k = 0 through 19 on each side before forming bigrams. This controls token
count but leaves character counts and token composition free to vary.
"""]
    for mode in ("all", "nonadjacent"):
        lines.extend([f"## {mode}", "",
                      "|Metric|Group|Sheets|Genuine delta|Mean delta|Excess|Upper hits / total|p|",
                      "|---|---|---:|---:|---:|---:|---:|---:|"])
        for metric in ("char2", "length", "char2_20"):
            report = out[mode][metric]
            for group in (*BLOCKS, "pooled"):
                r = report[group]
                d = r["delta"]
                lines.append(f"|{metric}|{group}|{r['sheets']}|{d['genuine']:.7f}|"
                             f"{d['assignment_mean']:.7f}|{d['excess']:.7f}|"
                             f"{r['upper_hits']} / {r['assignments']}|{r['p_upper']:.6g}|")
        lines.extend(["", "|Pooled excess|Same|Opposite|rv|vr|Omission p range|",
                      "|---|---:|---:|---:|---:|---:|"])
        for metric in ("char2", "length", "char2_20"):
            report = out[mode][metric]
            ps = [r["p_upper"] for r in report["leave_one_quire_out"].values()]
            cells = "|".join(f"{report['pooled'][k]['excess']:.7f}"
                             for k in ("same", "opposite", "rv", "vr"))
            lines.append(f"|{metric}|{cells}|{min(ps):.6g} to {max(ps):.6g}|")
        lines.append("")
    return "\n".join(lines)


if __name__ == "__main__":
    data = run(sys.argv[1])
    Path("perm.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
    Path("notes.md").write_text(notes(data), encoding="utf8")
