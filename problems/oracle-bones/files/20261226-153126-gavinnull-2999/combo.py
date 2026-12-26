#!/usr/bin/env python3
"""在题目中提供片号时，“用法 + 著录层”的组合能否超过单用其中一种。

用法：python3 combo.py corpus.json 1,2 out.json    （组号用逗号分隔）    只用标准库，单线程。
出题、去重和内置方法照抄 problems/oracle-bones/tools/reliability.py 与 usage.py（同一套随机调用），
因此题目与 reliability.py --set 组号 逐题相同；另外记录每条用例的片号。
著录层与 20261226-133417-gavinnull-443b 的 period.py 相同：P1 1–19753，P1附 19754–22536，P2 22537–26878，
P3 26879–31968，P4 31969–35342，P5 35343–39476；HD 为花园庄东地。

三种方法（并列时都按并列数平分计分）：
  U  内置方法：前后各两字与整条用字两种相似度之和；
  S  只看著录层：题干与选项层计数向量的余弦；
  C  U + λ·S。λ 只在第 1 组上从 GRID 中选（8 格合计得分最高，并列取较小的 λ），第 2 组只用选定的 λ。
阴性对照：把著录层标签在全部片之间随机置换（保持各层片数），再算 S 和 C。
"""
import json, math, os, random, subprocess, sys
from collections import Counter

if os.environ.get("PYTHONHASHSEED") != "0":  # 整条用字来自集合，固定哈希种子以便逐数重现
    sys.exit(subprocess.run([sys.executable, *sys.argv], env={**os.environ, "PYTHONHASHSEED": "0"}).returncode)

SIZES, SAME, QUESTIONS, BOOT = (1, 2, 4, 8), 0.6, 600, 2000
GRID = (0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 3.0, 5.0)


def stratum(piece):
    if piece.startswith("HD"):
        return "HD"
    n = int(piece[1:])
    for hi, name in ((19753, "P1"), (22536, "P1附"), (26878, "P2"), (31968, "P3"), (35342, "P4"), (39476, "P5")):
        if n <= hi:
            return name
    return "摹本"


# ---- 以下照抄 reliability.py / usage.py ----
def words(line):
    return set(line) - {"□", "◎"}


def alike(a, b):
    return len(a & b) >= SAME * len(a | b)


def examples(corpus, deciphered):
    occ = {}
    for piece, lines in corpus:
        for line in lines:
            for ch in dict.fromkeys(line):
                if ch != "□" and (len(ch) == 1 if deciphered else ch.startswith("[")):
                    hidden = ["◎" if c == ch else c for c in line]
                    occ.setdefault(ch, []).append((piece, hidden, words(hidden)))
    out = {}
    for ch, rows in occ.items():
        keep = out[ch] = []
        for row in rows:
            if not any(row[0] == old[0] or alike(row[2], old[2]) for old in keep):
                keep.append(row)
    return out


def pick(rng, rows, n, taken):
    got = []
    for row in rng.sample(rows, len(rows)):
        if not any(row[0] == old[0] or alike(row[2], old[2]) for old in taken + got):
            got.append(row)
            if len(got) == n:
                return got
    return []


def make(rng, occ, size, n=QUESTIONS):
    """与 reliability.make 相同的随机调用；另返回目标字、各组原始用例和答案位置。"""
    pool = sorted(c for c, rows in occ.items() if 2 * size <= len(rows) < 4 * size)
    out = []
    while len(out) < n:
        for ch in rng.sample(pool, len(pool))[:n - len(out)]:
            own = rng.sample(occ[ch], 2 * size)
            groups, taken = [own[size:]], list(own)
            for other in rng.sample(pool, len(pool)):
                if len(groups) == 5:
                    break
                got = pick(rng, occ[other], size, taken) if other != ch else []
                if got:
                    groups.append(got)
                    taken += got
            order = rng.sample(range(5), 5)
            out.append({"target": ch, "stem": own[:size], "groups": [groups[k] for k in order], "answer": order.index(0)})
    return out, pool


def features(contexts):
    f = Counter()
    for line, i in contexts:
        for d in (-2, -1, 1, 2):
            j = i + d
            ch = line[j] if 0 <= j < len(line) else ("^" if j < 0 else "$")
            if ch != "□":
                f[(d, ch)] += 1 if abs(d) == 1 else 0.5
    return f


def weights(all_features):
    df = Counter(k for f in all_features for k in f)
    n = len(all_features)
    return {k: math.log(1 + n / v) for k, v in df.items()}


def similarity(a, b, w):
    va = {k: math.sqrt(v) * w.get(k, 1) for k, v in a.items()}
    vb = {k: math.sqrt(v) * w.get(k, 1) for k, v in b.items()}
    dot = sum(v * vb[k] for k, v in va.items() if k in vb)
    na = math.sqrt(sum(v * v for v in va.values()))
    nb = math.sqrt(sum(v * v for v in vb.values()))
    return dot / (na * nb) if na and nb else 0.0


def whole(contexts):
    out = {}
    for line, _ in contexts:
        for ch in words(line):
            out[ch] = out.get(ch, 0) + 1
    return out


def scores(groups, count):
    bags = [count(c) for c in groups]
    w = weights(bags)
    return [similarity(bags[0], b, w) for b in bags[1:]]


def usage_scores(stem, choices):
    """内置方法 combined 的各项得分（combined 取其中第一个最大值）。"""
    show = lambda rows: [(line, line.index("◎")) for _, line, _ in rows]
    groups = [show(stem)] + [show(c) for c in choices]
    return [a + b for a, b in zip(scores(groups, features), scores(groups, whole))]
# ---- 照抄部分结束 ----


def strata_scores(stem, choices, label):
    vec = lambda rows: Counter(label[p] for p, _, _ in rows)
    s0 = vec(stem)
    cos = lambda a, b: sum(a[k] * b[k] for k in a) / math.sqrt(sum(v * v for v in a.values()) * sum(v * v for v in b.values()))
    return [cos(s0, vec(c)) for c in choices]


def expected(sc, answer):
    top = max(sc)
    tied = [i for i, v in enumerate(sc) if top - v <= 1e-12]
    return 1 / len(tied) if answer in tied else 0.0


def combo(u, s, lam):
    return [a + lam * b for a, b in zip(u, s)]


def boot(rows, value, seed):
    """按目标字整群重抽，按题平均的 value 的 95% 区间（百分点）；每次重抽的分母为该次抽到的题数。"""
    by = {}
    for r in rows:
        by.setdefault(r["target"], []).append(value(r))
    cl = [(sum(v), len(v)) for v in by.values()]
    rng, k, out = random.Random(seed), len(cl), []
    for _ in range(BOOT):
        draw = [cl[rng.randrange(k)] for _ in range(k)]
        out.append(100 * sum(s for s, _ in draw) / sum(n for _, n in draw))
    out.sort()
    return [round(out[int(0.025 * BOOT)], 2), round(out[int(0.975 * BOOT) - 1], 2)]


def main(path, sets, out):
    corpus = json.load(open(path, encoding="utf-8"))
    label = {p: stratum(p) for p, _ in corpus}
    pieces = sorted(label)
    shuffled = [label[p] for p in pieces]
    random.Random("shuffle-strata").shuffle(shuffled)
    fake = dict(zip(pieces, shuffled))  # 阴性对照：各层片数不变，片与层的对应打乱
    rows = []
    for deciphered in (True, False):
        occ = examples(corpus, deciphered)
        for number in sets:
            for size in SIZES:
                qs, pool = make(random.Random(f"{number}-{size}-{deciphered}"), occ, size)
                for q in qs:
                    correct = q["groups"][q["answer"]]
                    u = usage_scores(q["stem"], q["groups"])
                    rows.append({
                        "set": number, "deciphered": deciphered, "size": size, "target": q["target"], "answer": q["answer"],
                        "u_first": int(u.index(max(u)) == q["answer"]), "u": u,
                        "s": strata_scores(q["stem"], q["groups"], label), "f": strata_scores(q["stem"], q["groups"], fake),
                        "same": bool({label[p] for p, _, _ in q["stem"]} & {label[p] for p, _, _ in correct}),
                        "any_hd": any(label[p] == "HD" for g in [q["stem"]] + q["groups"] for p, _, _ in g)})
                print(f"set {number} deciphered={deciphered} size={size} chars={len(pool)} done", file=sys.stderr, flush=True)
    for r in rows:
        r["U"] = expected(r["u"], r["answer"])
        r["S"] = expected(r["s"], r["answer"])
        r["Sf"] = expected(r["f"], r["answer"])
        r["C"] = {lam: expected(combo(r["u"], r["s"], lam), r["answer"]) for lam in GRID}
        r["Cf"] = {lam: expected(combo(r["u"], r["f"], lam), r["answer"]) for lam in GRID}
    report = {"grid": {}, "cells": [], "pooled": []}
    for number in sets:
        sub = [r for r in rows if r["set"] == number]
        report["grid"][number] = {str(lam): [round(sum(r["C"][lam] for r in sub), 2), round(sum(r["Cf"][lam] for r in sub), 2)] for lam in GRID}
    if 1 not in sets:
        sys.exit("λ 只能在第 1 组上选，须包含第 1 组")
    tune = report["grid"][1]
    lam = max(GRID, key=lambda x: (tune[str(x)][0], -x))  # 第 1 组 8 格合计最高，并列取较小的 λ
    report["lambda"] = lam
    tot = lambda g, k: round(sum(r[k] for r in g), 2)
    totc = lambda g, k: round(sum(r[k][lam] for r in g), 2)
    for number in sets:
        for deciphered in (True, False):
            for size in SIZES:
                g = [r for r in rows if r["set"] == number and r["deciphered"] == deciphered and r["size"] == size]
                report["cells"].append({"set": number, "deciphered": deciphered, "size": size, "n": len(g),
                                        "U_first": sum(r["u_first"] for r in g), "U": tot(g, "U"), "S": tot(g, "S"),
                                        "C": totc(g, "C"), "S_shuffled": tot(g, "Sf"), "C_shuffled": totc(g, "Cf")})
    for deciphered in (True, False):
        for size in SIZES:
            g = [r for r in rows if r["deciphered"] == deciphered and r["size"] == size]
            key = f"{size}-{deciphered}"
            cell = {"sets": sets, "deciphered": deciphered, "size": size, "n": len(g), "chars": len({r["target"] for r in g}),
                    "U_first": sum(r["u_first"] for r in g), "U": tot(g, "U"), "S": tot(g, "S"), "C": totc(g, "C"),
                    "S_shuffled": tot(g, "Sf"), "C_shuffled": totc(g, "Cf"),
                    "C_minus_U_ci": boot(g, lambda r: r["C"][lam] - r["U"], "cu-" + key),
                    "C_minus_S_ci": boot(g, lambda r: r["C"][lam] - r["S"], "cs-" + key),
                    "C_minus_U_shuffled_ci": boot(g, lambda r: r["Cf"][lam] - r["U"], "cuf-" + key)}
            # no_hd 是看过第一次结果后加的敏感性分析：题干和 5 个选项都不含 HD 用例
            for name, part in (("same_stratum", [r for r in g if r["same"]]), ("cross_stratum", [r for r in g if not r["same"]]),
                               ("no_hd", [r for r in g if not r["any_hd"]])):
                cell[name] = {"n": len(part), "chars": len({r["target"] for r in part}), "U": tot(part, "U"), "S": tot(part, "S"), "C": totc(part, "C"),
                              "C_minus_U_ci": boot(part, lambda r: r["C"][lam] - r["U"], f"{name}-{key}") if part else None,
                              "C_minus_S_ci": boot(part, lambda r: r["C"][lam] - r["S"], f"{name}-s-{key}") if part else None}
            report["pooled"].append(cell)
    if 2 in sets:  # 只在第 2 组上统计选定 λ 的结果，作为一次性检验
        g2 = [r for r in rows if r["set"] == 2]
        report["set2_all_cells"] = {"n": len(g2), "U": tot(g2, "U"), "S": tot(g2, "S"), "C": totc(g2, "C"), "C_shuffled": totc(g2, "Cf")}
    with open(out, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=1)
    print(json.dumps({"lambda": lam, "grid_set1": tune}, ensure_ascii=False))
    for c in report["cells"]:
        print(json.dumps(c, ensure_ascii=False))


if __name__ == "__main__":
    main(sys.argv[1], [int(x) for x in sys.argv[2].split(",")], sys.argv[3])
