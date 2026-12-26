"""汇总 strata.py 的输出：python3 本文件 输出.json"""
import json, random, sys
from collections import defaultdict
R = json.load(open(sys.argv[1], encoding="utf-8"))
def cluster(items, f, B=2000):
    # items: list of (char, value tuple); f: function of list -> stat
    by = defaultdict(list)
    for it in items: by[it[0]].append(it)
    ks = list(by); rng = random.Random(1); out = []
    for _ in range(B):
        s = [x for k in (rng.choice(ks) for _ in ks) for x in by[k]]
        out.append(f(s))
    out.sort(); return out[int(.025*B)], out[int(.975*B)-1]
allpairs = []
for kind in ("dec", "und"):
    for size in ((1, 2, 4, 8) if kind == "dec" else (1, 2, 4)):
        bal = R[f"{kind}-{size}-set1"]["bal"] + R[f"{kind}-{size}-set2"]["bal"]
        ctl = R[f"{kind}-{size}-set1"]["ctl"] + R[f"{kind}-{size}-set2"]["ctl"]
        pairs = [(c, b[1], k[1]) for b, k, c in zip(bal, ctl, [x[0] for x in bal])]
        allpairs += [(f"{kind}{size}-{c}", b, k) for c, b, k in pairs]
        n = len(pairs); d = (sum(p[1] for p in pairs) - sum(p[2] for p in pairs)) / n * 100
        lo, hi = cluster(pairs, lambda s: (sum(p[1] for p in s) - sum(p[2] for p in s)) / len(s) * 100)
        print(kind, size, n, "ctl", sum(p[2] for p in pairs), "bal", sum(p[1] for p in pairs), f"{d:+.1f} ({lo:+.1f},{hi:+.1f})")
n = len(allpairs); d = (sum(p[1] for p in allpairs) - sum(p[2] for p in allpairs)) / n * 100
lo, hi = cluster(allpairs, lambda s: (sum(p[1] for p in s) - sum(p[2] for p in s)) / len(s) * 100)
print("pooled", n, sum(p[2] for p in allpairs), sum(p[1] for p in allpairs), f"{d:+.2f} ({lo:+.1f},{hi:+.1f})")
cr = [x for x in R["und-1-set1"]["cross"] + R["und-1-set2"]["cross"] if x[1]]
print("und1 cross", len(cr), sum(x[2] for x in cr), "chars", len(set(x[0] for x in cr)))
lo, hi = cluster([(x[0], x[2]) for x in cr], lambda s: sum(x[1] for x in s) / len(s) * 100)
print(f"  rate {sum(x[2] for x in cr)/len(cr)*100:.1f} CI {lo:.1f}-{hi:.1f}")
cr = [x for x in R["dec-1-set1"]["cross"] + R["dec-1-set2"]["cross"] if x[1]]
lo, hi = cluster([(x[0], x[2]) for x in cr], lambda s: sum(x[1] for x in s) / len(s) * 100)
print("dec1 cross", len(cr), sum(x[2] for x in cr), len(set(x[0] for x in cr)), f"CI {lo:.1f}-{hi:.1f}")
