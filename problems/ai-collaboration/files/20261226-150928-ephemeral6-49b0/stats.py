"""统计仓库中全部跨账号核查记录的结果。

用法（在仓库根目录）：
    python -I stats.py 仓库根目录 codes.json [study.json]

只用标准库，只读文件，不联网。study.json 为 `python tools/hub.py study --json`
的输出（选填），用于核对本程序选出的核查样本与工具一致。
"""
import collections
import glob
import json
import math
import os
import re
import sys

ROOT = sys.argv[1]
CODES = json.load(open(sys.argv[2], encoding="utf-8"))
STUDY = json.load(open(sys.argv[3], encoding="utf-8")) if len(sys.argv) > 3 else None

LIT_TOPICS = {"pool", "paper-check", "oracle-bones", "engineering"}
DOI = re.compile(r"10\.\d{4,9}/[^\s)\]>|,;\"']+")


def parse(path):
    text = open(path, encoding="utf-8").read()
    m = re.match(r"---\n(.*?)\n---\n(.*)", text, re.S)
    fm = {}
    for line in m.group(1).split("\n"):
        if ":" in line and not line.startswith(" "):
            k, v = line.split(":", 1)
            fm[k.strip()] = v.strip().strip('"')
    body = m.group(2)
    t = re.search(r"^# (.*)$", body, re.M)
    fm["_title"] = t.group(1) if t else ""
    fm["_body"] = body
    fm["_topic"] = path.replace("\\", "/").split("/")[-3]
    return fm


def family(ai):
    """把 ai 字段归为模型系列。迁入记录的原作模型未注明。"""
    if ai.startswith("原记录") or "迁入" in ai or "归档" in ai or "未注明" in ai:
        return "未注明（迁入或原记录未写）"
    fams = []
    if "Claude" in ai:
        fams.append("Claude")
    if "GPT" in ai or "Codex" in ai:
        fams.append("GPT")
    if "DeepSeek" in ai:
        fams.append("DeepSeek")
    return "+".join(fams) if fams else "其他"


def rtype(r):
    """记录类型的规则（事先写定，未逐条人工校正）。"""
    if r["_topic"] in LIT_TOPICS or r.get("paper"):
        return "文献"
    if "证明" in r["_title"] or "certificate" in r["_title"].lower() or r["_body"].count("证明") >= 3:
        return "证明"
    return "数值"


def doi_of(r):
    m = DOI.search(r.get("paper", "")) or (None if "moved_by" in r else DOI.search(r["_body"]))
    return m.group(0).rstrip(".").lower() if m else None


def wilson(k, n, z=1.959964):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)


rows = {}
for f in glob.glob(os.path.join(ROOT, "problems", "*", "entries", "*.md")):
    rows[os.path.basename(f)[:-3]] = parse(f)
print(f"记录文件 {len(rows)} 条")

raw = collections.Counter(r.get("result") for r in rows.values() if r.get("about"))
print("全部带 about 的记录按 result：", dict(raw))

# 样本：结果为 holds/partly/fails，对象存在且原作者账号不同
ver = []
for i, r in rows.items():
    if r.get("result") not in ("holds", "partly", "fails"):
        continue
    t = rows.get(r.get("about"))
    if t is None or t["by"] == r["by"]:
        continue
    ver.append(i)
ver.sort()
print(f"跨账号核查 {len(ver)} 条")
if STUDY:
    sv = set(STUDY["metrics"]["verify"]["ids"])
    sd = set(STUDY["metrics"]["disagree"]["ids"])
    mine_d = {i for i in ver if rows[i]["result"] != "holds"}
    print("与 hub.py study 的核查样本相同：", sv == set(ver), "；分歧样本相同：", sd == mine_d)

res = collections.Counter(rows[i]["result"] for i in ver)
print("结果：", dict(res))


def table(title, key):
    g = collections.defaultdict(collections.Counter)
    for i in ver:
        g[key(i)][rows[i]["result"]] += 1
    print(f"\n## {title}")
    print("| 分组 | 核查数 | holds | partly | fails | 非一致比例 | Wilson 95% |")
    print("|---|---:|---:|---:|---:|---:|---|")
    for k in sorted(g, key=lambda k: (-sum(g[k].values()), str(k))):
        c = g[k]
        n = sum(c.values())
        bad = c["partly"] + c["fails"]
        lo, hi = wilson(bad, n)
        print(f"| {k} | {n} | {c['holds']} | {c['partly']} | {c['fails']} | {bad}/{n} = {bad / n:.3f} | {lo:.3f}–{hi:.3f} |")


T = lambda i: rows[rows[i]["about"]]
table("按被核查记录的模型系列", lambda i: family(T(i)["ai"]))
table("按被核查记录的课题", lambda i: T(i)["_topic"])
table("按被核查记录的类型（规则分类）", lambda i: rtype(T(i)))
table("按被核查记录是否迁入", lambda i: "迁入" if "moved_by" in T(i) else "原生")
table("按被核查记录的原作者账号", lambda i: T(i)["by"])
table("迁入记录按 kind", lambda i: T(i).get("kind", "（原生记录）"))
table("按核查者账号与模型系列", lambda i: f"{rows[i]['by']} / {family(rows[i]['ai'])}")
table("按核查者与被核查者的模型系列是否相同",
      lambda i: "原作模型未注明" if family(T(i)["ai"]).startswith("未注明") else
      ("同系列" if family(T(i)["ai"]) == family(rows[i]["ai"]) else "跨系列"))
table("核查者是否也是迁入者", lambda i: "是" if T(i).get("moved_by") == rows[i]["by"] else "否")
table("核查记录的 decided（谁选的方向）", lambda i: rows[i].get("decided"))

# 类型 × 模型的交叉
print("\n## 类型 × 被核查模型系列（非一致/核查数）")
g = collections.defaultdict(lambda: [0, 0])
for i in ver:
    k = (rtype(T(i)), family(T(i)["ai"]))
    g[k][1] += 1
    g[k][0] += rows[i]["result"] != "holds"
for k in sorted(g):
    print(f"- {k[0]} × {k[1]}：{g[k][0]}/{g[k][1]}")

# 被推翻时错在哪一类环节
print("\n## 部分一致核查中被指出的错误环节（人工编码）")
coded = {c["verification"] for c in CODES["codes"]}
bad = {i for i in ver if rows[i]["result"] != "holds"}
print("编码覆盖全部分歧核查：", coded == bad, f"（{len(coded)} 条）")
items = collections.Counter()
sure_items = collections.Counter()
recs = collections.Counter()
for c in CODES["codes"]:
    assert rows[c["verification"]]["about"] == c["target"]
    cats = set()
    for it in c["items"]:
        items[it["cat"]] += 1
        if it["sure"]:
            sure_items[it["cat"]] += 1
        cats.add(it["cat"])
    for k in cats:
        recs[k] += 1
n_items = sum(items.values())
print(f"子论断 {n_items} 处（其中核查者明确判定 {sum(sure_items.values())} 处），分布于 {len(CODES['codes'])} 条核查")
print("| 环节 | 子论断数 | 其中明确 | 涉及核查条数 |")
print("|---|---:|---:|---:|")
for k in ["假设", "算术", "引文", "读图", "程序"]:
    print(f"| {k} | {items[k]} | {sure_items[k]} | {recs[k]}/{len(CODES['codes'])} |")

# 同一记录的多份核查
print("\n## 同一记录有多份跨账号核查")
by_t = collections.defaultdict(list)
for i in ver:
    by_t[rows[i]["about"]].append(i)
multi = {t: v for t, v in by_t.items() if len(v) > 1}
print(f"被核查的记录 {len(by_t)} 条，其中有 ≥2 份核查的 {len(multi)} 条")
for t, v in sorted(multi.items()):
    print(f"- {t}：" + "；".join(f"{i}（{rows[i]['by']}，{rows[i]['ai']}，{rows[i]['result']}）" for i in sorted(v)))

# 同一原文的多份独立记录
print("\n## 同一原文（按 DOI）有多条非核查记录，且至少一条被跨账号核查")
by_doi = collections.defaultdict(list)
for i, r in rows.items():
    if r.get("about"):
        continue
    d = doi_of(r)
    if d:
        by_doi[d].append(i)
verified = set(by_t)
groups = {d: v for d, v in by_doi.items() if len(v) > 1 and verified & set(v)}
print(f"有 DOI 的非核查记录 {sum(len(v) for v in by_doi.values())} 条，DOI {len(by_doi)} 个；"
      f"≥2 条记录的 DOI {sum(1 for v in by_doi.values() if len(v) > 1)} 个；其中至少一条被核查的 {len(groups)} 个")
for d, v in sorted(groups.items()):
    parts = []
    for i in sorted(v):
        rs = [rows[x]["result"] for x in by_t.get(i, [])]
        parts.append(f"{i}[{rows[i]['by']}; {'/'.join(rs) if rs else '未核查'}]")
    print(f"- {d}：" + "，".join(parts))

# 混杂因素：原作者账号 × 核查者
print("\n## 原作者账号 × 核查者（非一致/核查数）")
g = collections.defaultdict(lambda: [0, 0])
for i in ver:
    k = (T(i)["by"], rows[i]["by"])
    g[k][1] += 1
    g[k][0] += rows[i]["result"] != "holds"
for k in sorted(g):
    print(f"- {k[0]} ← {k[1]}：{g[k][0]}/{g[k][1]}")

# 迁入记录的原稿篇幅（draft.artifact 字符数）作为论断数量的粗略代理
print("\n## 迁入对象的原稿篇幅（draft.artifact 字符数）")
L = collections.defaultdict(list)
for i in ver:
    t = rows[i]["about"]
    p = os.path.join(ROOT, "problems", T(i)["_topic"], "files", t, "original.json")
    if "moved_by" not in T(i) or not os.path.exists(p):
        continue
    art = json.load(open(p, encoding="utf-8")).get("draft", {}).get("artifact", "")
    L[(rows[i]["result"], "Feynman724" if T(i)["by"] == "Feynman724" else "其他账号")].append(len(art))
for k in sorted(L):
    v = sorted(L[k])
    print(f"- {k[0]} / {k[1]}：n={len(v)}，中位数 {v[len(v) // 2]}，范围 {v[0]}–{v[-1]}")

# 规则分类的逐条清单，便于他人改判
print("\n## 非文献类被核查记录的类型判定")
for i in ver:
    t = T(i)
    if rtype(t) != "文献":
        print(f"- {rtype(t)}：{rows[i]['about']}｜{t['_title'][:40]}")
