"""从新仓库抓取原型网站要用的数据，写成 site/records.js 和 site/texts.js。

records.js：记录元数据（首页和列表页用，体积小）。
texts.js：记录正文、网页版 AI 提示、课题说明和规则（记录页、课题页、方法页用）。

用法：
  python -I build_data.py <输出目录>            # 从仓库最新提交重新抓取
  python -I build_data.py <输出目录> --resplit  # 只把旧的 data.js 拆分，并补抓网页版 AI 提示
  python -I build_data.py <输出目录> --summary  # 只根据 records.js 重算 summary.js
需要已登录的 gh。只读取公开仓库内容，不写入任何远端。
"""
import json
import re
import subprocess
import sys
from pathlib import Path

REPO = "ai-native-research/OpenSciLang"
TOPICS = ["crystals", "oracle-bones", "ice", "ai-collaboration", "paper-check", "pool"]
EXTRA = ["legacy-1bf947d3cd92"]  # 首页引用的题库记录


def gh(path, raw=True):
    args = ["gh", "api", f"repos/{REPO}/{path}"]
    if raw:
        args += ["-H", "Accept: application/vnd.github.raw"]
    r = subprocess.run(args, capture_output=True)
    if r.returncode:
        return None
    return r.stdout.decode("utf-8")


def strip_front(md):
    if md.startswith("---"):
        end = md.find("\n---", 3)
        if end != -1:
            return md[end + 4:].lstrip("\n")
    return md


def web_prompt(page):
    """取出记录页里“网页版 AI 提示”折叠块中的提示原文。"""
    m = re.search(r"<summary>网页版 AI 提示</summary>\s*~~~text\n(.*?)\n~~~", page or "", re.S)
    return m.group(1) if m else None


def prompts_for(records, ids, sha):
    out = {}
    for r in records:
        if r["id"] not in ids:
            continue
        p = web_prompt(gh(f"contents/problems/{r['problem']}/pages/{r['id']}.zh.md?ref={sha}"))
        if p:
            out[r["id"]] = p
    return out


def slim(r):
    if "zh" in r:  # 已经是精简格式
        return r
    t = r.get("titles") or {}
    zh = t.get("zh") or r["title"]
    en = t.get("en") or (r["title"] if t.get("zh") else "")
    keep = {k: r.get(k) for k in ("id", "problem", "by", "ai", "decided", "at", "up", "uses", "about", "result", "status")}
    keep.update(zh=zh, en=en, nf=len(r.get("files") or []))
    return keep


FEATURED = ["crystal-counterexample", "ai-dissent", "usage-by-frequency", "transit-tss-two-groups", "ice-90"]


def group(status):
    """与 app.js 的 dotClass 一致：ok / split / open / rest。"""
    if "一致" in status and "不" not in status:
        return "ok"
    if re.search("分歧|待复查|不一致", status):
        return "split"
    if re.search("待研究|研究中", status):
        return "open"
    return "rest"


def summary(sha, rs):
    """首页只需要计数，单独写成很小的 summary.js。"""
    count = lambda f: sum(1 for r in rs if f(r))
    days = {}
    for r in rs:
        days[r["at"][:8]] = days.get(r["at"][:8], 0) + 1
    by = {r["id"]: r for r in rs}
    return {
        "sha": sha[:7], "latest": max(r["at"] for r in rs), "total": len(rs),
        "topics": len({r["problem"] for r in rs}),
        "byTopic": {t: count(lambda r, t=t: r["problem"] == t) for t in TOPICS},
        "groups": {g: count(lambda r, g=g: group(r["status"]) == g) for g in ("ok", "split", "open", "rest")},
        "waiting": count(lambda r: r["status"].startswith("未经他人验证")),
        "decided": {"human": count(lambda r: r["decided"] != "ai"), "ai": count(lambda r: r["decided"] == "ai")},
        "opus": count(lambda r: r["problem"] != "pool" and "Claude Opus" in (r["ai"] or "") and "原记录" not in (r["ai"] or "")),
        "days": days,
        "featured": {i: {k: by[i][k] for k in ("zh", "ai", "at", "by", "status", "problem")} for i in FEATURED if i in by},
        "people": people(rs),
    }


def people(rs):
    """参与人物：按记录数排序。只用仓库里公开的用户名和记录。"""
    out = {}
    for r in rs:
        p = out.setdefault(r["by"], {"name": r["by"], "records": 0, "checks": 0, "topics": {}, "latest": ""})
        p["records"] += 1
        if r.get("about"):
            p["checks"] += 1
        if r["problem"] != "pool":
            p["topics"][r["problem"]] = p["topics"].get(r["problem"], 0) + 1
        p["latest"] = max(p["latest"], r["at"])
    for p in out.values():
        p["topics"] = [t for t, _ in sorted(p["topics"].items(), key=lambda kv: -kv[1])]
    return sorted(out.values(), key=lambda p: (-p["records"], p["name"].lower()))


def emit(out, sha, records, bodies, topics, rules, prompts):
    out = Path(out)
    core = {"sha": sha[:7], "records": [slim(r) for r in records]}
    text = {"bodies": bodies, "topics": topics, "rules": rules, "prompts": prompts}
    dump = lambda o: json.dumps(o, ensure_ascii=False, separators=(",", ":"))
    (out / "summary.js").write_text("window.OSL_S=" + dump(summary(sha, core["records"])) + ";\n", encoding="utf-8")
    (out / "records.js").write_text("window.OSL_R=" + dump(core) + ";\n", encoding="utf-8")
    (out / "texts.js").write_text("window.OSL_T=" + dump(text) + ";\n", encoding="utf-8")
    print(sha[:7], len(records), "records,", len(bodies), "bodies,", len(prompts), "prompts,", len(topics), "topics")


def fetch(out):
    sha = json.loads(gh("commits/main", raw=False))["sha"]
    ref = f"?ref={sha}"
    state = json.loads(gh("contents/state.json" + ref))
    tree = json.loads(gh(f"git/trees/{sha}?recursive=1", raw=False))["tree"]
    paths = {t["path"] for t in tree if t["type"] == "blob"}

    bodies = {}
    for e in state:
        if e["problem"] == "pool" and e["id"] not in EXTRA:
            continue
        zh = f"problems/{e['problem']}/translations/{e['id']}.zh.md"
        src = zh if zh in paths else e["path"]
        md = gh(f"contents/{src}{ref}")
        if md:
            bodies[e["id"]] = strip_front(md)

    topics = {}
    for t in TOPICS:
        md = gh(f"contents/problems/{t}/README.zh.md{ref}")
        if md:
            topics[t] = md

    rules = gh(f"contents/zh/RULES.md{ref}")
    emit(out, sha, state, bodies, topics, rules, prompts_for(state, set(bodies), sha))


def resplit(out):
    src = Path(out, "data.js").read_text(encoding="utf-8")
    d = json.loads(src[src.index("=") + 1:].rstrip().rstrip(";"))
    full = json.loads(gh(f"commits/{d['sha']}", raw=False))["sha"]
    emit(out, full, d["records"], d["bodies"], d["topics"], d["rules"], prompts_for(d["records"], set(d["bodies"]), full))


def resummary(out):
    """只根据已有的 records.js 重算 summary.js，不访问网络。"""
    src = Path(out, "records.js").read_text(encoding="utf-8")
    d = json.loads(src[src.index("=") + 1:].rstrip().rstrip(";"))
    dump = lambda o: json.dumps(o, ensure_ascii=False, separators=(",", ":"))
    Path(out, "summary.js").write_text("window.OSL_S=" + dump(summary(d["sha"], d["records"])) + ";\n", encoding="utf-8")
    print("summary.js 已更新")


if __name__ == "__main__":
    mode = resplit if "--resplit" in sys.argv else resummary if "--summary" in sys.argv else fetch
    mode(sys.argv[1])
