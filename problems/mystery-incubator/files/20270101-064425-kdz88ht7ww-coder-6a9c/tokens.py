"""Exact stock tests on the six whole-field exclusions. Python 3.10+."""
import hashlib
import re
import sys
from itertools import combinations, product
from pathlib import Path

SHA = "43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2"
BASE = {"P008156":312, "P008240":12, "P008319":80,
        "P008518":1680, "P008790":1008, "P009208":1200}
C = dict(N30D=2, N30C=4, N24=12, N39B=24, N01=120, N14=720, N34=21600)
D = dict(N01=120, N14=1200, N23=7200)


def select(path):
    data = Path(path).read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA:
        sys.exit("Unexpected ATF SHA-256")
    seen, selected = set(), {}
    for block in re.split(rb"(?m)^&", data)[1:]:
        key = block.split()[0]
        if key in (b"P008212", b"P009204") or int(hashlib.sha256(key).hexdigest()[:8],16)%100 >= 65:
            continue
        assert key not in seen
        seen.add(key)
        if key.decode() in BASE:
            selected[key.decode()] = block.decode()
    assert len(seen) == 1016 and selected.keys() == BASE.keys()
    return selected


def extract(block, table):
    side = ""
    fields = {}
    for line in map(str.strip, block.splitlines()):
        if line.startswith("@") and not line.startswith("@column"):
            side = line.split()[0]
        if line.startswith(("@", "$")):
            print(line)
        if not re.match(r"^\d", line):
            continue
        body = line.partition(" ")[2]
        _, comma, q = body.partition(",")
        if not comma:
            m = re.search(r"(?<!\S)\[?\d+\(N", body)
            q = body[m.start():] if m else ""
        if not q.strip():
            print("skip", line)
            continue
        face = {"@obverse":"o", "@reverse":"r", "@top":"t"}[side]
        name = face + str(1 + sum(k.startswith(face) for k in fields))
        parts = []
        for token in q.split():
            m = re.fullmatch(r"(\d+)\((N\w+)\)[#?!]*", token)
            assert m and int(m[1]) > 0
            parts.append((int(m[1]), table[m[2]]))
        fields[name] = parts
        print(name, line)
    return fields


def frontier(xs, fixed):
    # Signed balance -> greatest cumulative additions, with a realizing word.
    states = {0:(0,"")}
    for x in xs:
        nxt = {}
        for d,(p,w) in states.items():
            for role in ("+" if fixed and d < x else "+-."):
                net = d + {"+":x,"-":-x,".":0}[role]
                total = p + (x if role == "+" else 0)
                if net not in nxt or total > nxt[net][0]:
                    nxt[net] = total, w + role
        states = nxt
    return states


def faces(groups):
    # Reverse time on the reverse and exchange additions with withdrawals.
    a,b = ([x for k,g in groups.items() if k.startswith(f) for x in g] for f in "or")
    right = frontier(b,False)
    best = None
    for d,(p,u) in frontier(a,False).items():
        if d < 0 or d not in right or p < max(a):
            continue
        q,v = right[d]
        if q >= max(b) and (best is None or p+q-d > best[0]):
            best = p+q-d,u+"/"+v.translate(str.maketrans("+-","-+"))
    if best:
        stock = added = 0
        for word,xs in zip(best[1].split("/"),(a,b),strict=True):
            for role,x in sorted(zip(word,xs,strict=True),key=lambda z:"+.-".index(z[0])):
                assert role == "+" or stock >= x
                stock += {"+":x,"-":-x,".":0}[role]
                added += x if role == "+" else 0
        assert stock == 0 and added == best[0]
    return best


def solve(xs, fixed):
    states = frontier(xs,fixed)
    if 0 not in states:
        return None
    total, word = states[0]
    pairs = list(zip(word,xs,strict=True))
    if not fixed:
        pairs.sort(key=lambda pair:"+.-".index(pair[0]))
    stock = incoming = 0
    for role,x in pairs:
        if role == "+":
            stock += x
            incoming += x
        elif role == "-":
            assert stock >= x
            stock -= x
        else:
            assert stock >= x or (not fixed and total < max(xs))
    assert stock == 0 and incoming == total
    return total, word


def minimum(groups, fixed):
    candidates = [k for k,g in groups.items() if len(g)>1]
    for size in range(len(candidates)+1):
        wins = []
        for mask in combinations(candidates,size):
            xs = [x for k,g in groups.items() for x in (g if k in mask else [sum(g)])]
            ans = solve(xs,fixed)
            if ans and ans[0] >= max(xs):
                wins.append((mask,ans))
        if wins:
            return size,wins
    return None


def report(fields, baseline=None):
    for level in ("field","token","impression"):
        groups = {}
        for k,parts in fields.items():
            tokens = [n*x for n,x in parts]
            groups[k] = {"field":[sum(tokens)], "token":tokens,
                         "impression":[x for n,x in parts for _ in range(n)]}[level]
        xs = sum(groups.values(),[])
        free, fixed = solve(xs,False), solve(xs,True)
        if level == "field" and baseline is not None:
            assert free[0] == baseline < max(xs)
        assert not fixed or max(xs) <= fixed[0] <= free[0]
        print(level, "M",max(xs),"E",*free,"fixed",fixed,"groups",groups)
        if baseline is not None:
            face = faces(groups)
            assert not face or max(xs) <= face[0] <= free[0]
            assert not fixed or (face and face[0] >= fixed[0])
            print(" faces",face)
        if level != "field" and baseline is not None:
            for mode in (False,True):
                hit = minimum(groups,mode) if (fixed if mode else free[0]>=max(xs)) else None
                assert bool(hit) == bool(fixed if mode else free[0]>=max(xs))
                print(" minimum", "fixed" if mode else "free", hit)


def tests():
    for xs in product(range(1,4),repeat=4):
        free, fixed = 0, None
        for roles in product((-1,0,1),repeat=4):
            s = p = 0
            ok = True
            for c,x in zip(roles,xs):
                ok &= c == 1 or s >= x
                s += c*x
                p += x if c == 1 else 0
            if s == 0:
                free = max(free,p)
                if ok:
                    fixed = max(fixed or 0,p)
        assert solve(xs,False)[0] == free
        ans = solve(xs,True)
        assert (ans and ans[0]) == fixed


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        sys.exit("Usage: python tokens.py INPUT.atf")
    tests()
    records = select(sys.argv[1])
    for key,e in BASE.items():
        print("\n",key)
        fields = extract(records[key], D if key=="P008518" else C)
        report({k:v for k,v in fields.items() if k[0] != "t"},e)
        if "t1" in fields:
            print("Sensitivity including top last")
            report(fields)
