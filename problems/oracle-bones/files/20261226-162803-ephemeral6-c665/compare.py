"""Compare yo5h3 and tq26t, and test Heji-number clustering as a usage signal.

Usage: python -I compare.py path/to/corpus.json
Standard library only. Deterministic (fixed seed).
"""
import json, re, sys, random, math
sys.stdout.reconfigure(encoding="utf-8")
from collections import Counter, defaultdict

PREP = {"在", "于", "往"}
corpus = json.load(open(sys.argv[1], encoding="utf-8"))

occ = defaultdict(list)  # ch -> [(piece, line_idx, line, pos)]
for piece, lines in corpus:
    for li, line in enumerate(lines):
        for i, ch in enumerate(line):
            if ch != "□":
                occ[ch].append((piece, li, line, i))

def prev(line, i):
    return line[i - 1] if i > 0 else "^"

def nxt(line, i):
    return line[i + 1] if i + 1 < len(line) else "$"

def hnum(p):
    m = re.fullmatch(r"H(\d+)", p)
    return int(m.group(1)) if m else None

A, B = "[yo5h3]", "[tq26t]"
print("== Part 1: yo5h3 vs tq26t ==")
for t in (A, B):
    o = occ[t]
    pieces = sorted({p for p, *_ in o}, key=lambda p: (p[:2] == "HD", hnum(p) or int(p[2:])))
    nhd = sum(1 for p, *_ in o if p.startswith("HD"))
    pv = Counter(prev(l, i) for _, _, l, i in o)
    nx = Counter(nxt(l, i) for _, _, l, i in o)
    final = sum(1 for _, _, l, i in o if i == len(l) - 1)
    zai_final = sum(1 for _, _, l, i in o if i == len(l) - 1 and prev(l, i) == "在")
    print(t, "n=", len(o), "pieces=", len(pieces), "HD tokens=", nhd)
    print("  pieces:", " ".join(pieces))
    print("  prev:", dict(pv.most_common()))
    print("  next:", dict(nx.most_common()))
    print("  line-final:", final, " of which 在X line-final:", zai_final)
    co = Counter()
    for p, li, l, i in o:
        for ch in set(l):
            if ch not in ("□", t):
                co[ch] += 1
    print("  top co-occurring in same line:", co.most_common(12))

sa = {p for p, *_ in occ[A]}
sb = {p for p, *_ in occ[B]}
print("shared pieces:", sorted(sa & sb))
# 2x2: HD vs H tokens. Fisher exact (two-sided) by enumeration
def fisher(a, b, c, d):
    n1, n2, m1 = a + b, c + d, a + c
    N = n1 + n2
    def pr(x):
        return math.comb(n1, x) * math.comb(n2, m1 - x) / math.comb(N, m1)
    p0 = pr(a)
    return sum(pr(x) for x in range(max(0, m1 - n2), min(n1, m1) + 1) if pr(x) <= p0 * (1 + 1e-9))
ahd = sum(1 for p, *_ in occ[A] if p.startswith("HD")); bhd = sum(1 for p, *_ in occ[B] if p.startswith("HD"))
print("HD tokens yo5h3 %d/%d, tq26t %d/%d, Fisher p=%.2e" % (ahd, len(occ[A]), bhd, len(occ[B]), fisher(ahd, len(occ[A]) - ahd, bhd, len(occ[B]) - bhd)))
# pieces-level too
ap = len({p for p in sa if p.startswith("HD")}); bp = len({p for p in sb if p.startswith("HD")})
print("HD pieces yo5h3 %d/%d, tq26t %d/%d, Fisher p=%.3g" % (ap, len(sa), bp, len(sb), fisher(ap, len(sa) - ap, bp, len(sb) - bp)))
# base rate of HD among all tokens
alltok = sum(len(v) for v in occ.values()); hdtok = sum(1 for v in occ.values() for p, *_ in v if p.startswith("HD"))
print("corpus HD token share %.3f" % (hdtok / alltok))
# Which other chars follow 在 at line end in HD, frequency>=5 ? (shared slot)
slot = Counter()
for piece, lines in corpus:
    for l in lines:
        if len(l) >= 2 and l[-2] == "在":
            slot[(piece.startswith("HD"), l[-1])] += 1
print("line-final 在X, HD:", [(c, n) for (h, c), n in slot.most_common() if h][:10])
print("line-final 在X, H :", [(c, n) for (h, c), n in slot.most_common() if not h][:10])

print()
print("== Part 2: Heji-number clustering ==")
# For every char with >=5 distinct H pieces: best window of width W containing most of its H pieces
W = 30
def cluster(ch):
    nums = sorted({hnum(p) for p, *_ in occ[ch] if hnum(p) is not None})
    best, lo = 0, 0
    for j in range(len(nums)):
        while nums[j] - nums[lo] > W:
            lo += 1
        if j - lo + 1 > best:
            best, bstart = j - lo + 1, nums[lo]
    return nums, best, (bstart if best else None)

def ratio(ch, only_h=True):
    o = [x for x in occ[ch] if (hnum(x[0]) is not None) or not only_h]
    known = [x for x in o if prev(x[2], x[3]) != "□"]
    k = sum(1 for x in known if prev(x[2], x[3]) in PREP)
    return k, len(known), len(o)

rows = []
for ch in occ:
    nums, best, start = cluster(ch)
    if len(nums) >= 5:
        k, n, tot = ratio(ch)
        rows.append((ch, len(nums), best, start, k, n))
clustered = [r for r in rows if r[2] >= 5 and r[2] / r[1] >= 0.5]
print("chars with >=5 H pieces:", len(rows), "; clustered (>=5 pieces and >=half within %d numbers):" % W, len(clustered))
for r in sorted(clustered, key=lambda r: r[3]):
    ch, np_, best, start, k, n = r
    print("  %-9s Hpieces=%3d inwindow=%3d start=H%-6d prev在/于/往 (H only, known prev) %d/%d" % (ch, np_, best, start, k, n))

# Pool: positional ratio for clustered vs non-clustered (H tokens only, prev known)
def pool(rs):
    k = sum(r[4] for r in rs); n = sum(r[5] for r in rs)
    return k, n
unc = [r for r in rows if r not in clustered]
print("pooled clustered: %d/%d ; non-clustered: %d/%d" % (pool(clustered) + pool(unc)))

# Band test: tokens on H pieces numbered 7900-8299 vs all H
def band_ratio(lo, hi, exclude=()):
    k = n = 0
    for ch, v in occ.items():
        if ch in PREP or ch in exclude:
            continue
        for p, li, l, i in v:
            h = hnum(p)
            if h is None or not (lo <= h < hi):
                continue
            pv = prev(l, i)
            if pv == "□":
                continue
            n += 1; k += pv in PREP
    return k, n
for lo, hi in [(7900, 8300), (8000, 8200), (0, 40000)]:
    k, n = band_ratio(lo, hi)
    print("band H%d-H%d: tokens preceded by 在/于/往 %d/%d = %.3f" % (lo, hi - 1, k, n, k / n))
# Null: random 400-wide bands, distribution of ratio
random.seed(0)
hs = sorted({hnum(p) for p, _ in corpus if hnum(p) is not None})
vals = []
for _ in range(200):
    lo = random.choice([h for h in hs if h < 37000])
    k, n = band_ratio(lo, lo + 400)
    if n >= 300:
        vals.append(k / n)
vals.sort()
k, n = band_ratio(7900, 8300)
print("null 400-wide bands (n>=300 tokens): %d bands, median %.3f, 95th pct %.3f, max %.3f; share >= H7900-8299: %d/%d" % (
    len(vals), vals[len(vals) // 2], vals[int(len(vals) * 0.95)], vals[-1], sum(v >= k / n for v in vals), len(vals)))
# Which chars dominate the H7900-8299 band after 在/于/往
c = Counter()
for ch, v in occ.items():
    for p, li, l, i in v:
        h = hnum(p)
        if h is not None and 7900 <= h < 8300 and prev(l, i) in PREP and ch not in PREP:
            c[ch] += 1
print("most frequent after 在/于/往 in H7900-8299:", c.most_common(15))

print()
print("== Part 3: robustness ==")
# (a) band test excluding both target characters, and 在/往 only (drops 于, which also precedes deities)
def band_ratio2(lo, hi, preps, exclude):
    k = n = 0
    for ch, v in occ.items():
        if ch in PREP or ch in exclude:
            continue
        for p, li, l, i in v:
            h = hnum(p)
            if h is None or not (lo <= h < hi):
                continue
            pv = prev(l, i)
            if pv == "□":
                continue
            n += 1; k += pv in preps
    return k, n
for preps, lab in [(PREP, "在/于/往"), ({"在", "往"}, "在/往")]:
    for lo, hi in [(7900, 8300), (0, 40000)]:
        k, n = band_ratio2(lo, hi, preps, {A, B})
        print("excluding yo5h3,tq26t; %s; H%d-H%d: %d/%d = %.3f" % (lab, lo, hi - 1, k, n, k / n))
# (b) scan all non-overlapping 400-wide bands from H0, rank by ratio (both prep sets)
for preps, lab in [(PREP, "在/于/往"), ({"在", "往"}, "在/往")]:
    res = []
    for lo in range(0, 37600, 400):
        k, n = band_ratio2(lo, lo + 400, preps, set())
        if n >= 300:
            res.append((k / n, lo, k, n))
    res.sort(reverse=True)
    print("top 400-wide bands by %s ratio (of %d bands with >=300 tokens):" % (lab, len(res)),
          ["H%d-%d %d/%d=%.3f" % (lo, lo + 399, k, n, r) for r, lo, k, n in res[:5]])
# (c) tq26t H pieces relative to yo5h3 band
print("tq26t H piece numbers:", sorted(hnum(p) for p in sb if hnum(p)))
print("yo5h3 H piece numbers:", sorted(hnum(p) for p in sa if hnum(p)))
# (d) window width sensitivity for the clustered list: which clustered chars have pooled ratio >= 0.5
for Wt in (15, 30, 60):
    W = Wt
    rows2 = []
    for ch in occ:
        nums, best, start = cluster(ch)
        if len(nums) >= 5 and best >= 5 and best / len(nums) >= 0.5:
            k, n, tot = ratio(ch)
            if n and k / n >= 0.5:
                rows2.append("%s@H%d %d/%d" % (ch, start, k, n))
    print("W=%d clustered chars with ratio>=0.5:" % Wt, rows2)
