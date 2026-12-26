"""独立重做著录层配平检验。在仓库根目录运行：PYTHONHASHSEED=0 python3 本文件 输出.json
出题和评分直接调用 problems/oracle-bones/tools/reliability.py，配平与对照重抽为自写。"""
import sys, random, re, json, os
from collections import Counter, defaultdict
sys.path.insert(0, "problems/oracle-bones/tools")
import reliability as R
def st(p):
    if p.startswith('HD'): return 'HD'
    n = int(p[1:])
    for hi, s in ((19753,'P1'),(22536,'P1附'),(26878,'P2'),(31968,'P3'),(35342,'P4'),(39476,'P5')):
        if n <= hi: return s
res = {}
for deciphered in (True, False):
    occ = R.examples(deciphered)
    piece_of = {id(line): p for rows in occ.values() for p, line, _ in rows}
    char_of = {id(line): c for c, rows in occ.items() for _, line, _ in rows}
    rowobj = {id(r[1]): r for rows in occ.values() for r in rows}
    for size in (1, 2, 4, 8):
        for number in (1, 2):
            qs, ans, nchars = R.make(random.Random(f"{number}-{size}-{deciphered}"), occ, size)
            right = [R.combined(q) == a for q, a in zip(qs, ans)]
            # strata
            cross = []; bal = []; ctl = []
            brng = random.Random(f"mine-{number}-{size}-{deciphered}")
            pool = sorted(c for c, rows in occ.items() if 2*size <= len(rows) < 4*size)
            for q, a, ok in zip(qs, ans, right):
                g = q["given"]; cg = q["choices"][a]
                sg = Counter(st(piece_of[id(l)]) for l, _ in g); sc = Counter(st(piece_of[id(l)]) for l, _ in cg)
                ch = char_of[id(g[0][0])]
                cross.append((ch, not (set(sg) & set(sc)), ok))
                taken = [rowobj[id(l)] for l, _ in g] + [rowobj[id(l)] for l, _ in cg]
                # balanced & control resample
                def draw(balanced):
                    groups = []; tk = list(taken)
                    for other in brng.sample(pool, len(pool)):
                        if len(groups) == 4: break
                        if other == ch: continue
                        rows = occ[other]
                        if balanced:
                            need = dict(sc); got = []
                            for row in brng.sample(rows, len(rows)):
                                s = st(row[0])
                                if need.get(s, 0) > 0 and not any(row[0] == o[0] or R.alike(row[2], o[2]) for o in tk + got):
                                    got.append(row); need[s] -= 1
                                    if len(got) == size: break
                            if len(got) < size: got = []
                        else:
                            got = R.pick(brng, rows, size, tk)
                        if got: groups.append(got); tk += got
                    return groups if len(groups) == 4 else None
                b = draw(True); c = draw(False)
                if b is None or c is None: continue
                show = lambda rows: [[line, line.index("◎")] for _, line, _ in rows]
                def score(groups):
                    order = brng.sample(range(5), 5)
                    allg = [cg] + [show(x) for x in groups]
                    qq = {"given": g, "choices": [allg[k] for k in order]}
                    return R.combined(qq) == order.index(0)
                bal.append((ch, score(b))); ctl.append((ch, score(c)))
            key = f"{'dec' if deciphered else 'und'}-{size}-set{number}"
            res[key] = dict(orig=sum(right), cross=cross, bal=bal, ctl=ctl)
            print(key, "orig", sum(right), "cross", sum(1 for x in cross if x[1]), sum(1 for x in cross if x[1] and x[2]),
                  "balanced n", len(bal), "ctl", sum(x[1] for x in ctl), "bal", sum(x[1] for x in bal), flush=True)
json.dump(res, open(sys.argv[1], "w", encoding="utf-8"), ensure_ascii=False)
