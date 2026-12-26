"""Crossref: works whose published year is exactly the registration year + 10.

Pages through https://api.crossref.org/works?filter=from-pub-date:2028-01-01
(Crossref metadata is CC0), keeps DOI, member, publisher, created, deposited,
published and the primary resource URL, and reports:
  - how many works have published year >= 2028 in total,
  - the distribution of (published year - created year),
  - for offset 10: how many also have the same month and day as the
    registration date, and how many resolve to a URL of the Janeway form
    .../article/id/<n>/ ; control offsets (2, 3, 100) for comparison,
  - counts by registration year and by month in the latest year.
Usage: python crossref_future_years.py   (standard library only; writes
crossref_future.jsonl as a cache and b10.csv with the offset-10 works)
"""
import collections, csv, json, os, re, time, urllib.parse, urllib.request

CACHE = "crossref_future.jsonl"
SELECT = "DOI,member,publisher,created,deposited,published,resource,type"

def fetch():
    if os.path.exists(CACHE):
        return [json.loads(l) for l in open(CACHE, encoding="utf8")]
    out, cur = [], "*"
    while True:
        q = urllib.parse.urlencode({"filter": "from-pub-date:2028-01-01", "rows": 1000,
                                    "cursor": cur, "select": SELECT})
        for k in range(6):
            try:
                req = urllib.request.Request("https://api.crossref.org/works?" + q,
                                             headers={"User-Agent": "future-year-check/1.0"})
                m = json.load(urllib.request.urlopen(req, timeout=120))["message"]; break
            except Exception as e:
                print("retry", e); time.sleep(5 * (k + 1))
        items = m["items"]; out += items
        print(len(out), "of", m["total-results"], flush=True)
        if not items: break
        cur = m["next-cursor"]; time.sleep(1)
    with open(CACHE, "w", encoding="utf8") as f:
        for it in out: f.write(json.dumps(it, ensure_ascii=False) + "\n")
    return out

def parts(it, key):
    p = ((it.get(key) or {}).get("date-parts") or [[None]])[0]
    return (p + [None, None, None])[:3]

items = {it["DOI"].lower(): it for it in fetch()}.values()   # de-duplicate pages
rows = []
for it in items:
    py, pm, pd_ = parts(it, "published"); cy, cm, cd = parts(it, "created")
    if py is None or cy is None: continue
    url = ((it.get("resource") or {}).get("primary") or {}).get("URL", "")
    rows.append(dict(doi=it["DOI"], member=it.get("member"), publisher=it.get("publisher"),
                     created=it["created"]["date-time"][:10], deposited=it["deposited"]["date-time"][:10],
                     published="-".join(str(x) for x in (py, pm, pd_) if x), offset=py - cy,
                     same_md=(pm, pd_) == (cm, cd), janeway=bool(re.search(r"/article/id/\d+", url)), url=url))
print("works with published >= 2028:", len(rows))
print("offset (published year - created year), top 10:",
      collections.Counter(r["offset"] for r in rows).most_common(10))
for k in (10, 2, 3, 100):
    g = [r for r in rows if r["offset"] == k]
    print(f"offset {k}: n={len(g)} same month-day={sum(r['same_md'] for r in g)} "
          f"Janeway-style URL={sum(r['janeway'] for r in g)}")
b = [r for r in rows if r["offset"] == 10]
late = [r for r in b if r["created"] >= "2022-07-01"]
print(f"offset 10, registered since 2022-07: {len(late)}, Janeway-style URL {sum(r['janeway'] for r in late)}, "
      f"members {len({r['member'] for r in late if r['janeway']})}, deposited==created {sum(r['deposited']==r['created'] for r in b)}")
print("offset 10 by registration year:", sorted(collections.Counter(r["created"][:4] for r in b).items()))
last = max(r["created"][:4] for r in b)
print(f"offset 10 by month in {last}:", sorted(collections.Counter(r["created"][:7] for r in b if r["created"][:4] == last).items()))
print("offset 10 Janeway-style, top publishers:", collections.Counter(r["publisher"] for r in b if r["janeway"]).most_common(6))
with open("b10.csv", "w", newline="", encoding="utf8") as f:
    w = csv.DictWriter(f, fieldnames=list(b[0])); w.writeheader(); w.writerows(sorted(b, key=lambda r: r["created"]))
