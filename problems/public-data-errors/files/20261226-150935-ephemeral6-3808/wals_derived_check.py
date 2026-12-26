"""WALS (CLDF, v2020.6): combined word-order features vs their components.

WALS features 95A, 96A and 97A are combinations of 83A (order of object and
verb) with 85A (adpositions), 90A (relative clauses) and 87A (adjectives).
Downloads values.csv and languages.csv of the WALS CLDF dataset
(https://github.com/cldf-datasets/wals, tag v2020.6; WALS Online, CC BY 4.0)
and reports for every language:
  - hard contradictions (both combination and components determinate but
    the combination differs from the one derived from the components),
  - combinations with a determinate value (1-4) whose components are missing,
  - languages with both components but no combination value, and whether
    their components derive exactly the orphaned combination value of a
    language with the same family/genus,
  - 81A (order of S, O, V) against 83A, as a control.
Usage: python wals_derived_check.py   (standard library only)
"""
import collections, csv, io, os, urllib.request

TAG = "v2020.6"
BASE = f"https://raw.githubusercontent.com/cldf-datasets/wals/{TAG}/cldf/"

def table(name):
    p = f"wals_{TAG}_{name}"
    if not os.path.exists(p):
        open(p, "wb").write(urllib.request.urlopen(BASE + name, timeout=120).read())
    return list(csv.DictReader(io.open(p, encoding="utf8")))

vals = collections.defaultdict(dict); srcs = collections.defaultdict(dict)
for r in table("values.csv"):
    vals[r["Language_ID"]][r["Parameter_ID"]] = r["Value"]; srcs[r["Language_ID"]][r["Parameter_ID"]] = r["Source"]
langs = {r["ID"]: r for r in table("languages.csv")}

PAIRS = {"95A": "85A", "96A": "90A", "97A": "87A"}
def derive(comb, ov, other):
    if ov not in ("1", "2") or other not in ("1", "2"): return "5"
    if comb == "96A":   # 90A: 1 = NRel, 2 = RelN ; 96A: 1 OV&RelN 2 OV&NRel 3 VO&RelN 4 VO&NRel
        return {("1", "2"): "1", ("1", "1"): "2", ("2", "2"): "3", ("2", "1"): "4"}[(ov, other)]
    return {("1", "1"): "1", ("1", "2"): "2", ("2", "1"): "3", ("2", "2"): "4"}[(ov, other)]

cnt = collections.Counter(); orphans = []; comp_only = []
for l, d in vals.items():
    for comb, oth in PAIRS.items():
        has_c, has_a = comb in d, ("83A" in d and oth in d)
        if has_c and has_a:
            e = derive(comb, d["83A"], d[oth])
            if e == d[comb]: cnt[comb + " consistent"] += 1
            elif e != "5" and d[comb] != "5": cnt[comb + " HARD contradiction"] += 1
            else: cnt[comb + " soft (one side 'other/no dominant')"] += 1
        elif has_c and d[comb] in "1234":
            orphans.append((comb, l)); cnt[comb + " determinate, component(s) missing"] += 1
        elif has_a and not has_c:
            comp_only.append((comb, l, derive(comb, d["83A"], d[oth])))
for k in sorted(cnt): print(f"{k}: {cnt[k]}")

def name(l): return f"{l} ({langs[l]['Name']}, {langs[l]['Genus']}, glottocode {langs[l]['Glottocode']})"
print(f"\norphaned determinate combination values: {len(orphans)} records, {len({l for _, l in orphans})} languages")
for comb, l in orphans:
    d = vals[l]
    print(f"  {comb}={d[comb]} {name(l)}; 83A={d.get('83A','-')} {PAIRS[comb]}={d.get(PAIRS[comb],'-')}; "
          f"source of {comb}: {srcs[l][comb] or '(none)'}")
    # same-genus languages that have the components but no combination, deriving the same value
    for c2, l2, e in comp_only:
        if c2 == comb and e == d[comb] and langs[l2]["Genus"] == langs[l]["Genus"]:
            print(f"      candidate donor {name(l2)} derives {comb}={e}; sources 83A: {srcs[l2]['83A']}")
print(f"\nlanguages with components but no combination value: {len(comp_only)}")

# control: 81A (SOV=1 SVO=2 VSO=3 VOS=4 OVS=5 OSV=6 none=7) against 83A (OV=1 VO=2)
bad = [l for l, d in vals.items() if "81A" in d and "83A" in d and
       ((d["81A"] in ("1", "5", "6") and d["83A"] == "2") or (d["81A"] in ("2", "3", "4") and d["83A"] == "1"))]
print("\n81A vs 83A contradictions:", [name(l) for l in bad])
