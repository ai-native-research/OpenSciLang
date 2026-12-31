"""P009365. Run python reproduce.py [ATF]. No network or output files."""
import hashlib
import re
import sys
from itertools import product
from pathlib import Path

SHA = "43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2"
URL = "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Proto-Elamite+%28ca.+3100-2900+BC%29&format=atf&aspect=inscriptions&limit=2000"
ROOT = "https://github.com/ai-native-research/OpenSciLang/blob/ec7045762f55eb84fb057272ea25e52c3ea5fd69/problems/mystery-incubator/"
KEY = "20261231-150026-kdz88ht7ww-coder-a8ab"
ATF = """&P009365 = MDP 31, 025
#atf: lang qpc
@tablet
@obverse
$ beginning broken
1'. [... M278~f?] , [3(N14)] 8(N01)#
2'. M278~f , 2(N14) [5(N01)]
3'. [|M278+1(N24)|] , 3(N01)#
4'. M283~a1 , 5(N01)
5'. M276~e , 5(N01)
6'. M290~a# , 7(N01)
7'. M064~a , 1(N14)
@reverse
@column 1
1. M228~gb M278~f |M351+1(N14)| , 1(N34) 3(N01)
2. |M278+1(N24)| , [3(N01)]
3. M290~a , 7(N01)
4. M064~a , 1(N14)
5. M276~e , 5(N01)"""
WEIGHT = {"N01": 1, "N14": 10, "N34": 60}
PINS = {2: 1, 5: 5, 6: 3, 7: 4}
GRID = tuple(product(range(6, 10), (2, 3)))


def verify(raw):
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError("ATF SHA-256 mismatch")
    # Export has one trailing space per line, then two empty lines.
    exact = (ATF.replace("\n", " \n") + " \n\n\n").encode()
    if raw.count(b"&P009365") != 1 or exact + b"&P" not in raw:
        raise ValueError("ATF record mismatch")
    rows = [line.split(" , ") for line in ATF.splitlines() if " , " in line]
    values = [sum(int(n)*WEIGHT[s] for n, s in re.findall(r"(\d+)\((N\d+)\)", field))
              for _, field in rows]
    if values != [38,25,3,5,5,7,10,63,3,7,10,5]:
        raise ValueError("unexpected amounts")
    # Tablet-specific reconstruction of the earlier key matches, including brackets.
    labels = [re.sub(r"[\[\]?#]", "", label).split()[1:] for label, _ in rows]
    prior = tuple("".join(str(i) for i, tokens in enumerate(labels[:7], 1)
                          if set(tokens) & set(keys)) for keys in labels[7:])
    spare = "".join(i for i in "1234567" if i not in "".join(prior))
    if prior + (spare,) != ("12","3","6","7","5","4"):
        raise ValueError("prior key mismatch")
    return values[:7], values[7:], prior + (spare,)


def groups(unpin=False, omit=False):
    pins = PINS.copy()
    if unpin:
        del pins[5]
    choices = [(pins[i],) if i in pins else range(0 if omit else 1, 6)
               for i in range(1, 8)]
    for dest in product(*choices):
        if all(j in dest for j in range(1, 6)):
            yield tuple("".join(str(i) for i, d in enumerate(dest, 1) if d == j)
                        for j in (1,2,3,4,5,0))


def totals(o, g):
    return tuple(sum(o[int(i)-1] for i in group) for group in g)


def solve(o, r, u, v, unpin=False, omit=False):
    # Each pin is one-way. No inference from restored labels.
    layouts = list(groups(unpin, omit))
    for a, b in product(range(6), range(10)):
        amounts = [10*a+u, 20+b, v] + o[3:]
        for g in layouts:
            x, t, y, z, w, lost = totals(amounts, g)
            if (x,y,z,w) == (r[0], *r[2:]) and t > 0:
                yield a, b, t, g, lost


def minimum(o, r, u, v):
    # Editorial digits fixed. Each deficit can be filled by nonnegative supply.
    amounts = [30+u,25,v] + o[3:]
    candidates = []
    for g in groups(omit=True):
        *used, mass = totals(amounts, g)
        deficits = tuple(t-s for t,s in zip(r,used))
        if min(deficits) >= 0:
            if mass != u+v-6+sum(deficits):
                raise ValueError("mass identity failed")
            candidates.append((mass,g,deficits))
    return min(candidates)


def verify_floor():
    """P009365, no pins. Return minimum mass and all optimal destination words."""
    def solve(u, v, a=3, b=5, t=3):
        rows = (10*a+u, 20+b, v, 5, 5, 7, 10)
        room = [63, t, 7, 10, 5]
        best, words = sum(rows)+1, []

        def visit(word, lost):
            nonlocal best
            if lost > best:
                return
            if len(word) == len(rows):
                if lost < best:
                    best = lost
                    words.clear()
                words.append(word)
                return
            x = rows[len(word)]
            for j, space in enumerate(room):
                if x <= space:
                    room[j] -= x
                    visit(word+str(j+1), lost)
                    room[j] += x
            visit(word+"0", lost+x)

        visit("", 0)
        return best, tuple(sorted(words))

    results = {}
    for u in range(1, 10):
        for v in (1, 2, 3):
            mass, words = results[u, v] = solve(u, v)
            if mass != (0 if u <= 3 else 5 if u <= 8 else 25):
                raise ValueError((u, v, mass))
            if 4 <= u <= 8:
                expected = tuple("11"+d+pair+"34"
                                 for d in ("12" if u+v <= 8 else "2")
                                 for pair in ("05", "50"))
                if words != expected:
                    raise ValueError((u, v, words))
    for u in (6, 7, 8):
        for v in range(4, 10):
            if solve(u, v)[0] != v+5:
                raise ValueError((u, v))
        for v in (2, 3):
            for t in range(1, 10):
                expected = 5 if t < 5 else 0
                if v > max(8-u, t if t < 5 else t-5):
                    expected += v
                if solve(u, v, t=t)[0] != expected:
                    raise ValueError((u, v, t))
    for args in ((8,3,2), (8,3,3,0)):
        if solve(*args)[0] != 0:
            raise ValueError(args)
    return results


def main(raw):
    o, r, prior = verify(raw)
    print(URL, "https://cdli.earth/artifacts/9365",
          ROOT+"entries/"+KEY+".md#L49",
          ROOT+"files/"+KEY+"/ledger_rules.py#L15-L93", sep="\n")
    print("SHA256 OK", SHA, "\n"+ATF)
    print("Common weights", WEIGHT, "editorial o,r", o, r)
    if totals(o, prior) != (*r,5) or sum(o) != 93 or sum(r) != 88:
        raise ValueError("prior reconciliation failed")
    print("#1761 dev 138 reconstruction D+S: 38+25=63; 88 of 93;", prior, "o4 unassigned")
    print("Pins", PINS, "whole rows, nonempty r1..5, no hidden supply; a=0..5 b=0..9")
    print("mode u v a b r2 | r1 r2 r3 r4 r5 omitted (row IDs) | omitted mass")
    for mode, free, skip in (("full",False,False), ("free5",True,False),
                             ("partial",False,True), ("both",True,True)):
        for u, v in GRID:
            rows = sorted(solve(o,r,u,v,free,skip))
            for a,b,t,g,m in rows:
                print(mode,u,v,a,b,t,"|",*(s or "-" for s in g),"|",m)
            print("count",mode,u,v,len(rows),"r2=3:",sum(t==3 for _,_,t,_,_ in rows))
    print("Editorial a=3 b=5 r2=3: omitted W=u+v-6+H; lost supply H>=0")
    for u,v in GRID:
        print("u v",u,v,"W >=",u+v-6,"whole-row minimum, groups, H1..5",minimum(o,r,u,v))


    print("No sign pins. Nonnegative hidden contributions allowed in every group.")
    print("Each destination digit gives the reverse index for o1..7, 0 for omitted.")
    for (u,v),(mass,words) in verify_floor().items():
        print("u v min omitted layouts", u, v, mass, len(words), "examples", words[:4])


if __name__ == "__main__":
    if len(sys.argv) > 2:
        print("usage: python reproduce.py [ATF]")
        sys.exit(2)
    try:
        main(Path(sys.argv[1] if sys.argv[1:] else "proto_elamite.atf").read_bytes())
    except (OSError, ValueError) as error:
        print("FAIL", "cannot read ATF" if isinstance(error,OSError) else error)
        sys.exit(1)
