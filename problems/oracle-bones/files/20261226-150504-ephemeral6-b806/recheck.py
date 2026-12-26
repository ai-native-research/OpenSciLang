import random, sys, json, math
from collections import Counter
sys.path.insert(0, "problems/oracle-bones/tools")
from usage import corpus, features, similarity, weights
pieces = corpus()
occ = {}
for p, lines in pieces:
    for line in lines:
        for i, ch in enumerate(line):
            if ch != "□": occ.setdefault(ch, []).append((p, line, i))
T = "[7b9lf]"
print("n target", len(occ[T]))
def bag(ctx):
    b = Counter()
    for line, i in ctx:
        s = set(c for j, c in enumerate(line) if j != i and c != "□")
        b.update(s)
    return b
cands = [c for c, v in occ.items() if len(c) == 1 and len(v) >= 8]
print("cands", len(cands))
ctx = {c: [(l, i) for _, l, i in occ[c]] for c in cands}
F = [{c: features(ctx[c]) for c in cands}, {c: bag(ctx[c]) for c in cands}]
W = [weights(list(f.values())) for f in F]
mine_all = [(l, i) for _, l, i in occ[T]]
def top(sample, use, k=10, excl=()):
    m = [features(sample), bag(sample)]
    sc = {c: sum(similarity(m[u], F[u][c], W[u]) for u in use) for c in cands if c not in excl}
    return sorted(sc, key=lambda c: -sc[c])[:k], sc
cooc = set(c for l, i in mine_all for c in l if c != "□") - {T}
for name, use in (("feat", [0]), ("both", [0, 1]), ("bag", [1])):
    full, sc = top(mine_all, use)
    for seed in (0, 1, 2, 3):
        rng, keep = random.Random(seed), Counter()
        for _ in range(20):
            keep.update(top(rng.sample(mine_all, len(mine_all)//2), use)[0])
        print(name, seed, " ".join(f"{c}{keep[c]}" for c in full), "max", max(keep.values()))
    print(name, "scores", " ".join(f"{c}:{sc[c]:.3f}" for c in full))
    print(name, "cooc in top10:", [c for c in full if c in cooc])
# exclude co-occurring chars
for name, use in (("feat-excl", [0]), ("both-excl", [0, 1])):
    full, sc = top(mine_all, use, excl=cooc)
    rng, keep = random.Random(0), Counter()
    for _ in range(20):
        keep.update(top(rng.sample(mine_all, len(mine_all)//2), use, excl=cooc)[0])
    print(name, " ".join(f"{c}{keep[c]}" for c in full), "max", max(keep.values()))
print("cooc", "".join(sorted(cooc)))
print("--- seeds 0..49, 盾 stability")
for name, use in (("feat", [0]), ("both", [0, 1])):
    full, _ = top(mine_all, use)
    vals = []; mx=[]
    for seed in range(50):
        rng, keep = random.Random(seed), Counter()
        for _ in range(20):
            keep.update(top(rng.sample(mine_all, len(mine_all)//2), use)[0])
        vals.append(keep["盾"]); mx.append(max(keep[c] for c in full))
    print(name, "盾 mean", sum(vals)/50, "min", min(vals), "max", max(vals), ">=15:", sum(v>=15 for v in vals), "top10-max>=15:", sum(v>=15 for v in mx))
