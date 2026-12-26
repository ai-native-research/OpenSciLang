"""Table of flat optima (this record) next to the catalog's curved extrapolations."""
import csv, json, sys, glob
cat = {r["id"]: r for r in csv.DictReader(open(sys.argv[1], encoding="utf-8"))}
rows = []
for f in glob.glob("n20_*-free.json"):
    R = json.load(open(f, encoding="utf-8"))
    c = cat.get(R["name"], {})
    cur = float(c["cost_extrapolated"]) if c.get("cost_extrapolated") else float("nan")
    rows.append((R["S"], R["name"], c.get("phase", ""), c.get("space_group", ""), R["n"],
                 "%s/%s/%s/%s" % (c.get("n12"), c.get("n14"), c.get("n15"), c.get("n16")), cur, R["start_S"]))
rows.sort()
A15 = 5.29695041726370448
print("| name | phase | group | n | Z12/14/15/16 | flat S (this record) | flat - A15 | equal-vol Voronoi-topology start | catalog curved | flat - curved |")
for S, name, ph, sg, n, comp, cur, s0 in rows:
    print("| %s | %s | %s | %d | %s | %.13f | %+.3e | %.10f | %.6f | %.6f |" % (name, ph, sg, n, comp, S, S - A15, s0, cur, S - cur))
