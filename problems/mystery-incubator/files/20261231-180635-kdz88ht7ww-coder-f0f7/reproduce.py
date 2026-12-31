"""python reproduce.py proto_elamite.atf  (Python 3.8+, standard library)"""
import hashlib
import re
import sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path

SHA = "43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2"


def check(ok, message):
    if not ok:
        raise SystemExit("FAILED: " + message)


def read(path):
    raw = Path(path).read_bytes()
    check(hashlib.sha256(raw).hexdigest() == SHA, "export SHA-256 mismatch")
    print("P009043 MDP 26, 355   SHA-256", SHA)
    block = raw.decode().split("&P009043 = ")[1].split("&")[0]
    faces = []
    for tag, face, last, missing in zip("or", block.split("@reverse"), (17, 10),
                                   ({1, 4, 17}, {4, 10})):
        rows = {}
        lines = re.findall(r"^(\d+)\. ([^\n]*)", face, re.M)
        check([int(i) for i, _ in lines] == list(range(1, last+1)), "line IDs")
        for i, line in lines:
            amount = line.partition(",")[2].strip()
            if amount in ("", "[...]"):
                continue
            terms = []
            for token in amount.split():
                m = re.fullmatch(r"(\d+)\((N\w+)\)", token)
                check(m, token)
                terms.append((int(m[1]), m[2]))
            rows[int(i)] = terms
            print(f"{tag}{i}", line.partition(",")[0].strip())
        check(set(range(1, last+1)) - rows.keys() == missing, "quantity IDs")
        faces.append(rows)
    return faces


def values(h=10, a=Q(1, 2), f=Q(7, 15), mixed=None):
    # Only the bundle F occurs. Never infer its components separately.
    def face(rows, override):
        out = {}
        for i, terms in rows.items():
            w = dict(N01=1, N14=override.get(i, h), N08A=a)
            bundle = [(n, k) for n, k in terms if k not in w]
            check(bundle in ([], [(2, "N39B"), (2, "N30C")]), "fraction bundle")
            out[i] = sum(n*w[k] for n, k in terms if k in w) + (f if bundle else 0)
        return out
    oi, ri = {None: (None, None), "M292": (12, 7), "M102~a": (14, 9)}[mixed]
    return face(O, {oi: 6}), face(R, {ri: 6})


def identities():
    # Equality of affine forms follows from equality at zero and the three axes.
    for h, a, f in ((0,0,0), (1,0,0), (0,1,0), (0,0,1)):
        o, r = values(h, a, f)
        d = sum(r.values()) - sum(o.values())
        small = r[3]+r[5]+r[6] - o[9]-o[10]-o[11]
        check(d == h-12-2*a and small == 1, "net and small deficits")
        check(d+o[12] == 2*h-7-2*a and d+o[14] == 3*h-10-2*a, "omissions")
        check(r[9]-o[14] == 6 and r[2]-o[12] == 1+a, "remaining spaces")
        check(small+r[2]-o[12] == 2+a and r[5] == 1, "combined deficit")
    print("H>=6, 0<A,F<1: net H-12-2A; omitting o12/o14 costs at least",
          "2H-7-2A / 3H-10-2A; otherwise small deficit 1 plus 1+A.")


def nominal_checks(o, r, sums, free, reachable, best):
    # All mass-optimal used sets, without restricting the number of gaps.
    unused = [tuple(i for j, i in enumerate(o) if not (u >> j) & 1)
              for u, v in enumerate(sums) if v == best and (reachable >> u) & 1]
    check(unused == [(6, 8)], "nominal minimum-mass omissions")
    print("Nominal minimum mass, sole unused set: o6 o8")

    # Keep exact packings by target set, distinguishing even equal amounts.
    # If exact packing fails, remove one target and supply it with a new row.
    # Conversely, removing all supplemented targets leaves an exact packing.
    packed = {frozenset(): 1}
    cost = {frozenset(): 0}
    for i, t in r.items():
        matches = [s for s, v in enumerate(sums) if v == 30*t]
        for prior, masks in list(packed.items()):
            targets = prior | {i}
            hit = 0
            for s in matches:
                hit |= (masks & free[s]) << s
            packed[targets] = hit
            cost[targets] = 0 if hit else 1 + min(cost[targets - {j}] for j in targets)
    core = {2, 3, 5, 6, 7, 8}
    counts = Counter(cost.values())
    check(len(cost) == 256 and counts == {0: 200, 1: 52, 2: 4}, "subset counts")
    check(all((n == 2) == (core <= t) for t, n in cost.items()), "six targets")
    print("Nominal 256 subsets, minimum added rows -> subsets:", dict(sorted(counts.items())))
    print("Two iff all present: r2 r3 r5 r6 r7 r8")


def minima(o, r, nominal=False):
    # Bit u represents the set of used sources encoded by mask u.
    # free[s] keeps exactly masks disjoint from s. Adding s then shifts by s.
    sums, free = [0], [(1 << (1 << len(o))) - 1]
    for v in o.values():
        b = len(sums)
        clear = free[0] // ((1 << b) + 1)  # alternating b ones and b zeros
        free += [x & clear for x in free]
        sums += [x + int(30*v) for x in sums]
    check(all((30*v) % 1 == 0 for v in (*o.values(), *r.values())), "integer scale")
    reachable = 1
    exact = [1]  # exact[k] can fill k targets exactly, skipping all others
    for t in sorted(r.values()):
        target = int(30*t)
        nxt, hit = 0, exact + [0]
        for s, mass in enumerate(sums):  # includes the empty subset
            if mass <= target:
                nxt |= (reachable & free[s]) << s
            if mass == target:
                for k, masks in enumerate(exact):
                    hit[k+1] |= (masks & free[s]) << s
        reachable, exact = nxt, hit
    # Each skipped target can be supplied in full by one new row.
    count = len(r) - max(k for k, masks in enumerate(exact) if masks)
    best = max(v for u, v in enumerate(sums) if (reachable >> u) & 1)
    if nominal:
        nominal_checks(o, r, sums, free, reachable, best)
    return count, sum(r.values()) - Q(best, 30)


def verify(name, o, r, plan, expected, optimize=False):
    used = [i for group in plan.values() for i in group]
    check(plan.keys() == r.keys() and len(set(used)) == len(used), name)
    gaps = {j: r[j]-sum(o[i] for i in group) for j, group in plan.items()}
    check(min(gaps.values()) >= 0, name + " overdraw")
    positive = {j: str(x) for j, x in gaps.items() if x}
    check((len(positive), sum(gaps.values())) == expected, name + " gaps")
    print(name, "groups", plan, "unused", sorted(o.keys()-set(used)),
          "gaps", positive)
    if optimize:
        result = minima(o, r, nominal=(name == "Nominal"))
        check(result == expected, name + " independent minima")
        print("Independent minima: added rows %s, mass %s" % result)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    O, R = read(sys.argv[1])
    o, r = values()
    for tag, face in (("o", o), ("r", r)):
        print(*(f"{tag}{i}={v}" for i, v in face.items()), "sum", sum(face.values()))
    identities()
    base = {1:(2,16), 2:(12,), 3:(9,), 5:(10,), 6:(11,),
            7:(3,15,5), 8:(13,), 9:(7,14)}
    verify("Nominal", o, r, base, (2, Q(5,2)), True)
    reduced, plan = r.copy(), base.copy()
    del reduced[5], plan[5]
    plan[6] = (10,11)
    verify("Without r5", o, reduced, plan, (1, Q(3,2)), True)
    split = o.copy()
    check(split.pop(12) == 14+1, "o12 conservation")
    split.update({"12a":14, "12b":1})
    verify("Split o12=14+1", split, r,
           {**base, 2:(3,5,6,15), 6:(11,"12b"), 7:("12a",)}, (0,0))
    verify("M292 H=6", *values(mixed="M292"),
           {**base, 2:(12,8,6), 7:(3,5)}, (2,Q(3,2)))
    verify("M102~a H=6", *values(mixed="M102~a"),
           {**base, 1:(7,), 2:(3,5,6,15), 7:(14,), 9:(8,12,16)}, (1,1))

