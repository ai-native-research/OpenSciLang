"""Offline audit of Tsai Fig. 4. Supply a directory containing v1, v2, v3."""
import argparse
import csv
from collections import Counter
from math import isclose
from pathlib import Path

from scipy.stats import kstest, skew
from fetch import SHA256, verified

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("directory", type=Path)
root = parser.parse_args().directory
if not __debug__:
    raise SystemExit("Run without Python optimization to enable assertions.")
raw = {name: verified(name, (root / name).read_bytes()) for name in SHA256}
assert raw["v2/updated_Fig4.csv"] == raw["v3/Fig4.csv"]


def rows(name):
    return list(csv.reader(raw[name + ".csv"].decode("utf-8-sig").splitlines()))[1:]


def key(r):
    return r[0], r[1], r[-1].lower().replace("_", "-")


def gap(h, w):
    return abs((float(h) - float(w) + 180) % 360 - 180)


old, tail, f, g, new, wind = map(rows, (
    "v1/Fig4", "v1/Sup2", "v3/Fig1", "v3/Fig2", "v3/Fig4", "v3/Sup2"))
assert [(len(a), len({r[0] for r in a})) for a in (f, g)] == [(101,75), (104,85)]
assert not {r[0] for r in f} & {r[0] for r in g}
assert len(old) == len(new) == 72 and list(map(key, old)) == list(map(key, new))
assert all(a[3] != b[3] and a[4] != b[4] for a,b in zip(old,new))
assert all(abs(gap(r[2],r[3]) - float(r[4])) < 1e-6 for r in old + new)
assert len(tail) == 38 and all(r in old for r in tail[-16:])
for r in old + tail:
    assert sum(key(s) == key(r) and s[2] == r[2] for s in f + g) == 1

balloon = [r for r in f + g if r[-1] == "Balloon"]
assert len(wind) == 82 and Counter(tuple(r[:2]) for r in wind) == Counter(tuple(r[:2]) for r in balloon)
by_wind = {r[3]: r[:2] for r in wind}
assert len(by_wind) == 82
flights = [r for r in balloon if r[1].startswith("Autumn")]
owner = {r[2]: r[0] for r in flights}
released = [r for r in new if r[-1] == "Balloon"]
assert len(owner) == len(flights) == len(released) == 64
assert Counter(map(key, flights)) == Counter(map(key, released))
ids = Counter(r[0] for r in released)
assert len(ids) == 63 and ids["GES94"] == 2
assert all(by_wind[r[3]] == r[:2] for r in released)
assert all(r[3] not in by_wind for r in new if r[-1] != "Balloon")

changed = [i for i,(a,b) in enumerate(zip(old,new),2) if a[2] != b[2]]
assert changed == list(range(43,59))
assert [i for i,r in enumerate(new,2) if r[-1] == "Balloon" and owner[r[2]] != r[0]] == changed
block = new[41:57]
assert [r[2] for r in block] == [r[2] for r in tail[-16:]]
assert [r[0] for r in block] == "EA161 EA27 EA43 MA11 MA13 MA30 MA62 MA63 EA113 EA193 MA2 MA39 MA79 MA80 MA86 EA130".split()
assert [owner[r[2]] for r in block] == "MA11 MA13 MA30 MA62 MA63 MA2 MA39 MA79 MA80 MA86 MA15 MA20 MA29 MA67 MA69 MA99".split()
freq = Counter(r[2] for r in released)
assert Counter(freq.values()) == {1:52, 2:6}
assert {owner[h] for h in owner if freq[h] == 2} == set("MA15 MA20 MA29 MA67 MA69 MA99".split())
assert {owner[h] for h in owner if not freq[h]} == set("EA161 EA27 EA43 EA113 EA193 EA130".split())
print("line ID heading_owner v1_heading v3_heading v3_wind reconstructed_gap")
for i in changed:
    a,b = old[i-2], new[i-2]
    print(i,b[0],owner[b[2]],a[2],b[2],b[3],round(gap(a[2],b[3]),9))

# Each reference contains n, count above 90, mean, type-3 skew, KS D and p.
groups = {
    "field": ((20,13,108.35337436,-.274869693,.199659858,.3547084663),
              (20,20,144.11413684,-.560747810,.574984089,8.580151853e-7)),
    "lab line": ((21,18,136.34043456,-1.314312663,.507551336,1.541126782e-5),
                 (21,20,147.10614927,-1.087063836,.547013408,2.010157088e-6)),
    "growth chamber": ((23,21,140.82730267,-1.471411451,.506035078,5.567049026e-6),)*2,
    "ground": ((8,4,75.51819317,-.03053149784,.346476322,.2312294410),
               (8,4,75.518193185,-.03053149855,.3464763225,.23122944091)),
}
# Published Fig. 4 skewness and p at manuscript precision.
paper = {"field": (-.275, .355), "lab line": (-1.31, None),
         "growth chamber": (-1.47, None), "ground": (-.0305, .231)}
print("group scenario n >90 mean skew D p")
for group, refs in groups.items():
    pairs = [(a,b) for a,b in zip(old,new) if key(b)[1:] == (
        ("Autumn growth chamber","ground-open") if group == "ground"
        else ("Autumn " + group,"balloon"))]
    for label, x, ref in zip(("v3","v1+v3"), (
            [float(b[4]) for a,b in pairs], [gap(a[2],b[3]) for a,b in pairs]), refs):
        n = len(x)
        d,p = kstest(x,"uniform",args=(0,180),alternative="two-sided",method="exact")[:2]
        stats = n,sum(v > 90 for v in x),sum(x)/n,skew(x)*((n-1)/n)**1.5,d,p
        assert all(isclose(v,w,rel_tol=1e-8,abs_tol=1e-12) for v,w in zip(stats,ref)), stats
        if label == "v3":
            s0,p0 = paper[group]
            assert float(f"{stats[3]:.3g}") == s0
            assert (p < .001 if p0 is None else round(p,3) == p0)
        print(group,label,*(f"{v:.10g}" for v in stats))
print("PASS")

