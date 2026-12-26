"""Energy (water.py, TIP4P) and ice core of every attached TIP4P structure; comparisons under two ice conventions.
Usage (from the repository root): python ATTACHMENT_DIR/analyze.py ATTACHMENT_DIR
  round 1: tip4p-n<N>-<noice|ice>[-strict].xyz   (the only round-1 endpoints that were kept)
  round 2: r2/n<N>-<noice|ice>-<chain>-s2.xyz    (all 30 round-2 endpoints)
core4  = water.py convention (at most the 4 nearest O within 3.5 A), the topic default
strict = only molecules with exactly 4 O within 3.5 A are classified (recheck.py, ice-baseline-tip4p-check)
Under each convention every structure is classified by its own core (>= 10 molecules = ice),
whatever kind of search produced it."""
import re, sys
from pathlib import Path
import numpy as np

sys.path[:0] = ["problems/ice/tools", "problems/ice/files/ice-baseline-tip4p-check"]
import water, recheck

d = Path(sys.argv[1])
files = [(p, "r1", "-") for p in sorted(d.glob("tip4p-n*.xyz"))] + [(p, "r2", None) for p in sorted((d / "r2").glob("n*-s2.xyz"))]
rows = []
for p, run, chain in files:
    m = re.match(r"(?:tip4p-)?n(\d+)-(noice|ice)(?:-strict|-(\w)-s2)?$", p.stem)
    n, search = int(m[1]), m[2]
    model, mols = next(water.read(p))
    r = water.report(mols, "tip4p")
    strict = recheck.ice_core(np.array(mols), 3.5, ("cubic", "hexagonal"))
    row = dict(n=n, run=run, search=search, chain=chain or m[3], E=r["energy"], core4=r["core"], strict=strict,
               force=r["force"], err=r["errors"], file=p.relative_to(d).as_posix())
    rows.append(row)
    print(f"{n} {run} {search:5} {row['chain']} E={row['E']:.4f} core4={r['core']} strict={strict} force={r['force']:.1e} {r['errors'] or ''} {row['file']}", flush=True)
rows = [r for r in rows if not r["err"]]
sizes = sorted({r["n"] for r in rows})


def best(sel, conv, ice):
    s = sorted((r for r in sel if (r[conv] >= 10) == ice), key=lambda r: r["E"])
    return s[0] if s else None


def fmt(r, conv):
    return f"{r['E']:.4f} ({r['run']} {r['chain']}, {conv} {r[conv]}, {r['file']})" if r else "none"


for conv in ("core4", "strict"):
    print(f"\n== Convention {conv}: ice = {conv} core >= 10, all structures of both rounds ==")
    for n in sizes:
        sel = [r for r in rows if r["n"] == n]
        a, b = best(sel, conv, False), best(sel, conv, True)
        diff = f"{b['E'] - a['E']:+.4f}" if a and b else "n/a"
        print(f"{n} no ice {fmt(a, conv)} | ice {fmt(b, conv)} | ice - no ice {diff}")
    print(f"-- round 2 only, by start-size group (A/C start smaller, B/D larger): min ice - min no ice")
    for n in sizes:
        out = []
        for grp in ("AC", "BD", "ABCD"):
            sel = [r for r in rows if r["n"] == n and r["run"] == "r2" and r["chain"] in grp]
            a, b = best(sel, conv, False), best(sel, conv, True)
            out.append(f"{grp} {b['E'] - a['E']:+.4f}" if a and b else f"{grp} n/a")
        print(n, "  ".join(out))

print("\n== Round 2: spread of the 4 chains of each search kind (max - min) ==")
for n in sizes:
    out = []
    for search in ("noice", "ice"):
        e = sorted(r["E"] for r in rows if r["n"] == n and r["run"] == "r2" and r["search"] == search)
        out.append(f"{search} {e[0]:.4f}..{e[-1]:.4f} spread {e[-1] - e[0]:.4f}" if e else f"{search} n/a")
    print(n, " | ".join(out))

print("\n== Round 2: same chain letter (same start, machine and time for both kinds): ice search - no-ice search ==")
for n in sizes:
    e = {(r["search"], r["chain"]): r["E"] for r in rows if r["n"] == n and r["run"] == "r2"}
    if e:
        print(n, "  ".join(f"{c} {e[('ice', c)] - e[('noice', c)]:+.4f}" for c in "ABCD" if ("ice", c) in e and ("noice", c) in e))
