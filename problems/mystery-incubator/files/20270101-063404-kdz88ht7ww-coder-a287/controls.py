"""Exact framed capacity census. Run python audit.py SOURCE.atf"""
import hashlib
import re
import sys
from fractions import Fraction as F
from pathlib import Path

PIN = '43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'
C = dict(N39C=F(1,2), N30D=1, N30C=2, N24=6, N39B=12,
         N01=60, N14=360, N34=10800, N45=3600)
DISTINCT = {'N39C','N30D','N30C','N24','N39B'}
TOKEN = re.compile(r'(\d+)\((N\w+)(@[bc])?\)([#?!]*)')

def corpus(path):
    raw = Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != PIN:
        raise ValueError("Unexpected ATF snapshot")
    pool = {}
    for block in re.split(rb'(?m)^&',raw)[1:]:
        pid = block[:7]
        if int(hashlib.sha256(pid).hexdigest()[:8],16)%100 < 65 and pid not in (b'P008212',b'P009204'):
            pool[pid.decode()] = block.decode()
    assert len(pool)==1016
    return pool

def fields(s):
    face = ''
    for line in map(str.strip,s.splitlines()):
        if line.startswith('@') and not line.startswith('@column'):
            face = {'@obverse':'o','@reverse':'r'}.get(line.split()[0],'')
        if face and line[:1].isdigit():
            number,body = line.split('.',1)
            yield face+number,body.split(',')[-1].strip()

def classify(s):
    rows, flags = [], set()
    if 'broken' in s: flags.add('break')
    for name,a in fields(s):
        if not a and name=='o1': continue
        tokens = [TOKEN.fullmatch(t) for t in a.split()]
        if not tokens or not all(tokens):
            flags.add('gap')
            continue
        pair = [0,0]
        signs = set()
        for token in tokens:
            n,k,b,d = token.groups()
            if k=='N1': k='N01'
            if d: flags.add('flag')
            if b=='@c': flags.add('@c')
            if k not in C: flags.add('outside')
            signs.add(k)
            pair[b=='@b'] += int(n)*C.get(k,0)
        if not signs & DISTINCT: flags.add('count')
        rows.append((name,*pair))
    return rows,flags

def equation(rows):
    a,b,c,d = [sum(row[i] for row in rows if row[0][0]==face)
               for face in 'or' for i in (1,2)]
    q = F(a-c,d-b) if b!=d else ('all' if a==c else 'none')
    return a,b,c,d,q

from itertools import product
from collections import Counter

def omissions(pid,rows):
    ob = [r for r in rows if r[0][0]=='o']
    rev = [r for r in rows if r[0][0]=='r']
    roots = Counter()
    for keep in product((0,1),repeat=len(ob)):
        if not any(keep): continue
        q = equation([r for r,k in zip(ob,keep) if k]+rev)[-1]
        if q=='all' or isinstance(q,F) and q>0:
            roots[q]+=1
            if pid=='P009051':
                print('omit',','.join(r[0] for r,k in zip(ob,keep) if not k) or '-',q)
    print(pid,'visible source subsets, fixed reverse',dict(sorted((str(k),v) for k,v in roots.items())))

def partitions(rows):
    src = [a for n,a,b in rows if n[0]=='o']
    rev = [(a,b) for n,a,b in rows if n[0]=='r']
    assert src==[14,12,3,4,2,7] and rev==[(32,0),(0,8),(2,0)]
    for layout in ((0,1,2),(0,0,1),(0,1,1),(0,1,0),(0,0,0)):
        # -1 omits an input. Each remaining input goes to exactly one block.
        blocks = range(max(layout)+1)
        hits = Counter()
        for dest in product(range(-1,len(blocks)),repeat=len(src)):
            q = equation([r for r,k in zip(rows,dest) if k>=0]+rows[len(src):])[-1]
            if q<=0: continue
            if all(sum(v for v,k in zip(src,dest) if k==i)==
                   sum(a+b*q for (a,b),k in zip(rev,layout) if k==i) for i in blocks):
                hits[q]+=1
        print('layout',layout,[(str(q),hits[q]) for q in sorted(hits)])

def main(path):
    counts = Counter()
    candidates = {}
    for pid,s in sorted(corpus(path).items()):
        data = list(fields(s))
        amounts = ' '.join(a for _,a in data)
        if '@b' not in amounts: continue
        rows,flags = classify(s)
        if not re.search(r'\(N\w+\)',amounts): flags.add('noPlain')
        if not any(n.startswith('r') for n,_ in data): flags.add('noR')
        reason = next((k for k in ('noR','noPlain','outside','count','@c','gap','break','flag') if k in flags),'clean')
        counts[reason]+=1
        ok = not flags.intersection({'outside','gap','noR','@c','noPlain'})
        print(pid,reason,','.join(sorted(flags)) or '-',*(equation(rows) if ok else ['-']))
        if reason in ('clean','break','gap','flag'):
            candidates[pid]=rows
            print(' ', ' / '.join(n+' '+a for n,a in data))
            if 'gap' in flags: print('known fields only',*equation(rows))
    print('first exclusion',counts)
    assert set(candidates)=={'P008321','P008442','P008559','P009051'}
    for pid,rows in candidates.items():
        if pid!='P008321': omissions(pid,rows)
    partitions(candidates['P009051'])

if __name__=='__main__':
    main(sys.argv[1])

