"""python sensitivity117.py FILE.atf. Parser and tables from boundary117.py. Table definitions and field rules adapted from release116 columns.py."""
from fractions import Fraction
import sys, re, hashlib
from pathlib import Path
from collections import Counter

def digest(x):
    return hashlib.sha256(x).hexdigest()
EXPECTED = '43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'

def table(keys, values):
    return dict(zip(('N' + k for k in keys.split()), values))
S = table('08A 01 14 34 48 45', [60, 120, 1200, 7200, 72000, 432000])
D = table('01 14 23 51 51G 54G', [120, 1200, 12000, 120000, 120000, 600000])
B = table('01 14 34 51 54', [120, 1200, 7200, 14400, 144000])
C = table('39C 30D 30C 24 39B 01 14 45 34 48 46', [1, 2, 4, 12, 24, 120, 720, 7200, 21600, 216000, 1296000])
tables = [S, D, B, C, {k + 'B': v for k, v in B.items()}, {k + '@b': v for k, v in C.items() if k not in ('N39C', 'N48', 'N46')}]

def value(q, t):
    total = 0
    for token in q.split():
        m = re.fullmatch('\\[?(\\d+)\\((N[\\w@]+)\\)[#?!\\]]*', token)
        if not m or m[2] not in t:
            return None
        total += int(m[1]) * t[m[2]]
    return total

def tokens(label):
    return re.sub(r'[#!?\[\]]', '', label).split()

def terminal(label, compounds):
    x = (tokens(label) or ['-'])[-1]
    if re.fullmatch(r'M\d+\S*', x) or (compounds and re.fullmatch(r'\|M\d+.*\|', x)):
        return x
    return '-'

names = 'S D B C B# C#'.split()
from functools import lru_cache
from collections import defaultdict

def fmt(x):
    return str(Fraction(x,120))

def parse(b):
    numbered=set()
    rows={'@obverse':[], '@reverse':[]}
    side=None
    marks=[]
    gaps=[]
    for i,line in enumerate(b.splitlines(),1):
        l=line.strip()
        if l.startswith('@') and not l.startswith('@column'):
            side=l.split()[0]
        if side not in rows: continue
        if l.startswith(('@','$','#')):
            if l.startswith(('@','$')) or re.search(r'rotat|turn|inver|rul|seal|blank|divid|horizontal|degree',l,re.I):
                marks.append((i,l))
            if l.startswith('$') and re.search('broken|missing',l,re.I): gaps.append((i,l))
        if not re.match(r'^\d',l): continue
        numbered.add(side)
        body=l.partition(' ')[2]
        a,c,q=body.partition(',')
        if not c:
            m=re.search(r'(?<!\S)\[?(?:\d+|n)\([Nn]',body)
            if m: a,q=body[:m.start()],body[m.start():]
        if q.strip():
            rows[side].append((i,l.split()[0],a.strip(),q.strip()))
        else:
            marks.append((i,'noamount '+l))
    if len(numbered)==2: return (*rows.values(),marks,gaps)

def readable(r):
    return all(re.fullmatch(r'\[?\d+\(N[\w@]+\)[#?!\]]*',x) for x in r[3].split())


# A pair (lower bound, flexible) describes a singleton or an unbounded interval.
def interval(xs, unit):
    return (sum(unit if x is None else x for x in xs), None in xs)

def overlap(a,b):
    return (a[0]<=b[0] or b[1]) and (b[0]<=a[0] or a[1])

def assign(labels,src,dst,unit):
    # Each source terminal goes to one indexed destination, many-to-one allowed.
    groups=defaultdict(list)
    for label,x in zip(labels,src):
        if label=='-': return None
        groups[label].append(x)
    items=sorted(((interval(xs,unit),a) for a,xs in groups.items()),reverse=True)
    targets=[interval([x],unit) for x in dst]
    @lru_cache(None)
    def solve(i,bins):
        if sum(x[0]<t[0] and not x[1] for x,t in zip(bins,targets))>len(items)-i:
            return None
        if i==len(items):
            return () if all(overlap(x,t) for x,t in zip(bins,targets)) else None
        (v,f),a=items[i]
        seen=set()
        for j,((w,g),t) in enumerate(zip(bins,targets)):
            signature=(w,g,t)
            if signature in seen or (not t[1] and w+v>t[0]): continue
            seen.add(signature)
            tail=solve(i+1,bins[:j]+((w+v,f or g),)+bins[j+1:])
            if tail is not None: return ((a,j+1),)+tail
    return solve(0,((0,False),)*len(dst))

def variants(n,h):
    for name,base in zip(names,tables):
        t=base.copy()
        if h:
            for sign in t:
                if sign.startswith('N14'): t[sign]=120*h
        unit=min(t.values())
        if 'N01' in t and n is not None: t['N02']=120*n
        yield name,t,unit

def scan(n,h):
    stats=defaultdict(set)
    print('\nN02',n if n is not None else 'excluded','N14',h or 'native')
    for key,o,r,tier in records:
        rows=o+r
        if tier.startswith('other') or not o or len(r)<2: continue
        labels=[terminal(x[2],False) for x in rows]
        opts=defaultdict(list)
        for name,t,u in variants(n,h):
            vals=tuple(None if x[3]=='[...]' else value(x[3],t) for x in rows)
            if any(v is None and x[3]!='[...]' for v,x in zip(vals,rows)): continue
            opts[vals,u if None in vals else 0].append(name)
        for j in range(1,len(r)):
            k=len(o)+j
            for (v,u),ts in opts.items():
                a,b=v[:k],v[k:]
                m,p,z=[sum(x is not None for x in part) for part in (v[:len(o)],v[len(o):k],b)]
                modes=['rawMulti' if len(b)>=2 else 'rawSingle']
                if m and p and z: modes.append('multi' if z>=2 else 'single')
                def add(event):
                    for mode in modes:
                        for group in {tier,tier.split('-')[0] if tier.startswith('ellipsis') else tier}:
                            stats[group,mode,event].add((key,j))
                add('eligible')
                left,right=interval(a,u),interval(b,u)
                if not overlap(left,right):
                    if key=='P008689' and j==6:
                        print('REJECT',key,j,ts,'lower/flexible',left,right)
                    continue
                add('mass')
                result=assign(labels[:k],a,b,u)
                if result is not None: add('map')
                print('HIT',key,j,tier,*modes,','.join(ts),'lower/flexible',left,right,
                      'missing',a.count(None),b.count(None),'map',result)
    for group in sorted({s[0] for s in stats}):
        for mode in ('multi','single','rawMulti','rawSingle'):
            def count(event):
                hits=stats[group,mode,event]
                return '%d/%d'%(len({x for x,j in hits}),len(hits))
            if stats[group,mode,'eligible']:
                print(group,mode,*(count(e) for e in ('eligible','mass','map')))
    return stats

raw=Path(sys.argv[1]).read_bytes()
assert digest(raw)==EXPECTED
blocks=re.split('(?m)^&',raw.decode())[1:]
records=[]
for block in blocks:
    data=parse(block)
    if data is None: continue
    o,r,marks,gaps=data
    bad={x[3] for x in o+r if not readable(x)}
    tier='complete' if not bad else 'ellipsis-only' if bad=={'[...]'} else 'other'
    records.append((block.split()[0],o,r,tier+('-damage' if gaps else '')))
print(digest(raw),len(blocks),len(records),sum(max(len(r)-1,0) for _,o,r,_ in records),Counter(t for _,o,r,t in records))
assert len(records)==613
print('Records/cuts: eligible mass map. ellipsis combines ellipsis-only with and without $ damage.')
print('multi/single require readable O, early R and >=2/1 readable late R. raw counts all fields including holes.')
print('HIT j counts early R fields. Internal units 1/120 N01. Native N14 follows table. Zero N02 retained.')
runs={(n,h):scan(n,h) for h in (None,6,10) for n in (1,0,2,None)}
base=runs[1,None]
assert base['complete','multi','mass']=={('P008310',13),('P008310',17)}
assert base['complete','multi','map']=={('P008310',17)}
print('\nUNION across eight forced settings, records/cuts')
for group in ('complete','complete-damage','ellipsis-only','ellipsis-only-damage','ellipsis'):
    for modes in [('multi',),('multi','single'),('rawMulti',),('rawMulti','rawSingle')]:
        counts=[]
        for event in ('eligible','mass','map'):
            hits=set().union(*(s[group,mode,event] for (n,h),s in runs.items() if h for mode in modes))
            counts.append((len({x for x,j in hits}),len(hits)))
            if event=='map' and len(modes)==1: print('mapped',group,modes,sorted(hits))
        print(group,'+'.join(modes),*counts)
assert all(('P008689',6) not in s['ellipsis','multi','mass'] for s in runs.values())
