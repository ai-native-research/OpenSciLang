"""独立重数“叀……用”配对。在仓库根目录运行：python3 problems/oracle-bones/files/20261226-150651-ephemeral6-1534/count.py
只用 Python 标准库和 problems/oracle-bones/data/corpus.json。"""
import json, sys
from collections import Counter
C = json.load(open("problems/oracle-bones/data/corpus.json", encoding="utf-8"))
AN = set("牛牢犬廌雞彘羊豚牝豖牡豕馬")  # 原统计的动物字表


def split(line):  # 拆字：多字项按码位拆开，编号保留
    return [c for it in line for c in ([it] if it.startswith("[") or len(it) == 1 else list(it))]


def unc(x):  # 待查字位：□ 或方括号编号
    return x == "□" or x.startswith("[")


def pairs(seg, lo, hi, every=False, no_buyong=False):
    for p, lines in C:
        for k, line in enumerate(lines):
            L = split(line) if seg else line
            for i, x in enumerate(L):
                if x != "叀":
                    continue
                for j in range(i + 1, len(L)):
                    if L[j] != "用":
                        continue
                    g = j - i - 1
                    ok = lo <= g <= hi and not (no_buyong and L[j - 1] == "不")
                    if ok:
                        yield p, k + 1, "".join(line), L[i + 1:j]
                    if not every and (ok or g > hi):
                        break


def summary(*a, **kw):
    tot = an = d = dn = pos = posn = 0
    sus = []
    for p, k, text, mid in pairs(*a, **kw):
        has_an = any(ch in AN for m in mid for ch in m)
        u = sum(unc(m) for m in mid)
        tot += 1; an += has_an
        if u:
            d += 1; pos += u; sus.append((p, k, text, u, has_an))
            if not has_an:
                dn += 1; posn += u
    return (tot, an, d, dn, pos, posn), sus


print("片数", len(C), "条数", sum(len(l) for _, l in C))
print("切分 间隔 | 总对数 含动物字 疑例 无动物字疑例 待查字位 无动物字疑例中的字位")
for name, args, kw in [("原项 1-4", (False, 1, 4), {}), ("拆字 1-4", (True, 1, 4), {}),
                       ("原项 0-3", (False, 0, 3), {}), ("原项 1-3", (False, 1, 3), {}),
                       ("原项 0-4 全部配对", (False, 0, 4), {"every": True}),
                       ("原项 1-4 排除不用", (False, 1, 4), {"no_buyong": True}),
                       ("拆字 1-4 排除不用", (True, 1, 4), {"no_buyong": True}),
                       ("原项 1-9", (False, 1, 9), {})]:
    print(name, *summary(*args, **kw)[0])
s, sus = summary(False, 1, 4)
print("疑例涉及片数", len({x[0] for x in sus}))
print("无动物字疑例的字位分布", sorted(Counter(x[3] for x in sus if not x[4]).items()))
print("同时含动物字的疑例", [x[:3] for x in sus if x[4]])
hd = [p for p, *_ in pairs(False, 1, 4) if p.startswith("HD")]
print("花东配对", len(hd), "片数", len(set(hd)))
if "--list" in sys.argv:
    for x in sus:
        print(*x, sep="\t")
