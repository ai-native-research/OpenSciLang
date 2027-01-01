"""python check.py PATH/TO/proto_elamite.atf   (Python 3.9+)"""
import re, sys
from pathlib import Path

raw = Path(sys.argv[1]).read_text(encoding="utf-8-sig")
block, = re.findall(r"(?ms)^&P008310\b.*?(?=^&|\Z)", raw)
rows = []
for line in block.splitlines():
    if line.startswith("@obverse"): side = "O"
    if line.startswith("@column"): side = "R" + line.split()[1]
    if not re.match(r"^\d", line) or not line.partition(",")[2].strip(): continue
    label, amount = re.sub(r"[#!?\[\]]", "", line).split(",")
    num, *words = label.split()
    a = b = 0
    for token in amount.split():
        n, code = re.fullmatch(r"(\d+)\((N01|N02|N14)\)", token).groups()
        if code == "N02": b += int(n)
        else: a += int(n) * (10 if code == "N14" else 1)
    rows.append((side+"."+num.rstrip("."), words, a, b))
o = sum(r[0].startswith("O") for r in rows)
k = sum(not r[0].startswith("R2") for r in rows)
T = [w[-1] for _,w,a,b in rows[k:]]
goal = [a for _,w,a,b in rows[k:]]
S = T + ["M003~b"]
assert len(set(S)) == 6 and goal == [12,17,3,9,1]
assert all(w[-1] in S for _,w,a,b in rows)
print("Sources", S, "targets", T, goal, "O ends", o, "R1 ends", k)
print("Numbered amount rows", *enumerate((r[0] for r in rows), 1))

def vector(part, weight, mode):
    v = [0]*6
    for _,words,a,b in part:
        for word in (words[-1:] if mode == "terminal" else words):
            if word in S: v[S.index(word)] += a + weight*b
    return v

def maps(v, targets):
    # Enumerate functions by destination index. Prune only impossible branches.
    if sum(v) != sum(targets) or sum(n>0 for n in targets)>len(v): return
    def visit(t, left, f):
        if t == len(v):
            if not any(left): yield f
            return
        for d,n in enumerate(left):
            if n >= v[t]:
                left[d] -= v[t]
                yield from visit(t+1,left,f+(d,))
                left[d] += v[t]
    yield from visit(0,targets.copy(),())

# Fixed R2. Every contiguous source interval, including every prefix.
for mode in ("terminal", "all-words"):
    for weight in range(3):
        print(mode, "N02", weight)
        hits = []
        for end in range(1,k+1):
            for start in range(end):
                v = vector(rows[start:end],weight,mode)
                fs = [tuple(T[d] for d in f) for f in maps(v,goal)]
                if not start and end in (o,k):
                    pooled = v[:5]
                    pooled[1] += v[5]
                    print(" prefix",end,v,"pooled",pooled,"exact maps",len(fs))
                if fs: hits.append((start+1,end,fs))
        print(" intervals",k*(k+1)//2,"hits (inclusive)",hits)

        gaps = []
        for i in range(1,k-1):
            for j in range(i+1,k):
                v = vector(rows[:i]+rows[j:k],weight,mode)
                for f in maps(v,goal): gaps.append((i+1,j,f))
        print(" omitted interior spans (first,last,map indices)",gaps)

        # Move the totals block itself, including every suffix. Treat each
        # field as a separate destination and its complement as sources.
        balanced = []
        for i in range(len(rows)):
            for j in range(i+1,len(rows)+1):
                v = vector(rows[:i]+rows[j:],weight,mode)
                amounts = [a+weight*b for _,w,a,b in rows[i:j]]
                if sum(v) == sum(amounts):
                    balanced.append((i+1,j,sum(1 for f in maps(v,amounts))))
        print(" balanced totals blocks (first,last,maps)",balanced)
