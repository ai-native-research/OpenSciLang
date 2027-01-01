"""python -B scope.py PATH_TO_ATF. Standard library. Extraction from release115 partial and extend."""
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
            return 0
        total += int(m[1]) * t[m[2]]
    return total

def records(raw):
    """Replicate ledger109 field extraction and retrospective split."""
    seen = set()
    for block in re.split(b'(?m)^&', raw)[1:]:
        key = block.split()[0]
        if int(digest(key)[:8], 16) % 100 >= 65 or key in [b'P008212', b'P009204']:
            continue
        if key in seen:
            raise ValueError('Duplicate ID')
        seen.add(key)
        rows = {'@obverse': [], '@reverse': []}
        side = None
        for l in block.decode().splitlines():
            l = l.strip()
            if l.startswith('@') and (not l.startswith('@column')):
                side = l.split()[0]
            if side not in rows or not re.match('^\\d', l):
                continue
            body = l.partition(' ')[2]
            a, c, b = body.partition(',')
            if not c:
                match = re.search('(?<!\\S)\\[?\\d+\\(N', body)
                if not match:
                    continue
                a, b = (body[:match.start()], body[match.start():])
            if b.strip():
                rows[side].append((a.strip(), b.strip()))
        o, r = rows.values()
        if o and len(r) >= 1:
            yield (key.decode(), len(o), o + r)
    if len(seen) != 1016:
        raise ValueError('Unexpected split')



raw=Path(sys.argv[1]).read_bytes()
if digest(raw)!=EXPECTED or not __debug__:sys.exit('Check digest and disable optimization')

from itertools import combinations


def tokens(label):
    return re.sub(r'[#!?\[\]]', '', label).split()

def terminal(label, compounds):
    x = (tokens(label) or ['-'])[-1]
    if re.fullmatch(r'M\d+\S*', x) or (compounds and re.fullmatch(r'\|M\d+.*\|', x)):
        return x
    return '-'

faces = ('@obverse','@reverse')
def vectors(fields):
    for name,t in zip('S D B C B# C#'.split(),tables):
        v = tuple(value(q,t) for a,q in fields)
        if v and min(v)>0:
            yield name,v

# Use release114 itself for baseline and split validation.
base = {k:(n,dict(vectors(f))) for k,n,f in records(raw) if dict(vectors(f))}
assert len(base)==98
samples = {'ellipsis':[], 'bare-n':[], 'partial':[]}
seen=set()
checked=set()
for block in re.split(b'(?m)^&',raw)[1:]:
    key=block.split()[0]
    if int(digest(key)[:8],16)%100>=65 or key in (b'P008212',b'P009204'):
        continue
    k=key.decode()
    seen.add(k)
    rows={s:[] for s in faces}
    omitted=[]
    audit=[]
    side=None
    for line in block.decode().splitlines():
        l=line.strip()
        if l.startswith('@') and not l.startswith('@column'):
            side=l.split()[0]
        if not re.match(r'^\d',l):
            continue
        body=l.partition(' ')[2]
        a,c,q=body.partition(',')
        if not c:
            m=re.search(r'(?<!\S)\[?(?:\d+|n)\([Nn]',body)
            if not m:
                audit.append((side,'no-field',l))
                continue
            a,q=body[:m.start()],body[m.start():]
        q=q.strip()
        if not q or side not in faces:
            audit.append((side,'outside' if q else 'empty',l))
        elif not all(re.fullmatch(r'\[?\d+\(N[\w@]+\)[#?!\]]*',x) for x in q.split()):
            omitted.append(q)
            audit.append((side,'OMIT',l))
        else:
            rows[side].append((a.strip(),q))
            audit.append((side,side[1].upper()+str(len(rows[side])),l))
    o,r=rows.values()
    n,m=len(o),len(r)
    f=o+r
    v=dict(vectors(f))
    if not n or not m or not v:
        continue
    if k in base:
        assert base[k]==(n,v)
        checked.add(k)
        continue
    assert omitted
    tier='partial' if any(re.search(r'\([Nn]',q) for q in omitted) else 'bare-n' if 'n' in omitted else 'ellipsis'
    assert tier=='partial' or set(omitted)<={'[...]','n'}
    samples[tier].append((k,n,f,v,audit))
assert len(seen)==1016 and checked==base.keys()
assert list(map(len,samples.values()))==[93,2,64]

def groups_for(n,f):
    reverse=[tokens(a) for a,q in f[n:]]
    ends=[terminal(a,False) for a,q in f[:n]]
    links=[tuple(j for j,r in enumerate(reverse) if x!='-' and x in r) for x in ends]
    return tuple(tuple(i for i,b in enumerate(links) if b==(j,)) for j in range(len(reverse)))


blocks={b.split()[0].decode():b.decode() for b in re.split(b'(?m)^&',raw)[1:] if b.split()[0].decode() in seen}
cases=[(k,n,f,base[k][1],[]) for k,n,f in records(raw) if k in base]+samples['ellipsis']
cases=sorted(row for row in cases if len(row[2])-row[1]>1)
print(EXPECTED,'split',len(seen),'D',D,'units 1/120 N01')
def cuts(k,fields):
    col=set()
    gap=set()
    row=set()
    side=prev=None
    i=0
    for l in map(str.strip,blocks[k].splitlines()):
        if i==len(fields): break
        if l.startswith('@') and not l.startswith('@column'): side=l.split()[0]
        a,q=fields[i]
        if side==faces[0] and re.match(r'^\d',l) and l.endswith(q) and l.partition(' ')[2].startswith(a):
            number=re.match(r"\d+'*",l)[0]
            if i and number!=prev: row.add(i)
            prev=number
            i+=1
        elif i and re.match(r'^[0-9@$]',l):
            gap.add(i)
            if l.startswith('@column'): col.add(i)
    assert i==len(fields),k
    ends=[terminal(a,False) for a,q in fields]
    pairs=[(i,(x,y)) for i,(x,y) in enumerate(zip(ends,ends[1:]))
           if i+1 not in gap and x!=y and '-' not in (x,y)]
    freq=Counter(pair for i,pair in pairs)
    starts=[i for i,pair in pairs if freq[pair]>1]
    # Earliest repeated contiguous pair anchors the sequence. Keep leading material in first batch.
    anchor=next((pair for i,pair in pairs if i in starts),None)
    repeat={i for i,pair in pairs if pair==anchor}
    if repeat: repeat.remove(min(repeat))
    return dict(column=col,gap=gap,number=row|col,pair=repeat,combined=repeat|gap)

def classify(g,j):
    if not g: return '-'
    d=[sum(w[i] for i in g)-w[n+j] for w in v.values()]
    return '=' if 0 in d else '>' if min(d)>0 else '<' if max(d)<0 else '?'

def score(gs):
    c=Counter()
    for j,g in enumerate(gs):
        if not groups[j]: continue
        status=classify(g,j)
        size='M' if len(g)>=2 else 'S' if g else 'X'
        c[size+status]+=1
        if len(groups[j])>=2:
            c['orig'+size+status]+=1
            if baseline[j]=='>': c['over'+size+status]+=1
            if baseline[j]=='=': c['hit'+size+status]+=1
    for t,w in v.items():
        hits=[j for j,g in enumerate(gs) if g and sum(w[i] for i in g)==w[n+j]]
        merged=[j for j in hits if len(gs[j])>=2]
        for label,js in [('different',[*hits]),('differentMerged',merged)]:
            if len({w[n+j] for j in js})>=2: c[label]=1
        if len(hits)==len(gs): c['allR']=1
        if sum(w[i] for g in gs for i in g)==sum(w[n:]) and any(gs): c['linkedSum']=1
    return c

stats={}
cohort=Counter()
def restrict(lo,hi):
    return [tuple(i for i in g if lo<=i<hi) for g in groups]
for k,n,f,v,_ in cases:
    tier='base' if k in base else 'ellipsis'
    equal=any(sum(w[:n])==sum(w[n:]) for w in v.values())
    cat='equal' if equal else 'unequal'
    cohort[tier,cat]+=1
    groups=groups_for(n,f)
    baseline=[classify(g,j) for j,g in enumerate(groups)]
    print('\n',k,tier,cat,n,len(groups),'groups 1-based',[[i+1 for i in g] for g in groups])
    for t,w in v.items(): print(t,'O',w[:n],'R',w[n:])
    rules={'whole':groups,'firstEntry':[g[:1] for g in groups],'lastEntry':[g[-1:] for g in groups]}
    spans={'whole':(0,n)}
    for kind,b in cuts(k,f[:n]).items():
        edges=[0,*sorted(b),n]
        print(kind,'edges',edges)
        for side,lo,hi in [('First',0,edges[1]),('Last',edges[-2],n)]:
            rules[kind+side]=restrict(lo,hi)
            spans[kind+side]=(lo,hi)
        # Diagnostic upper bound only. Enumerate every contiguous run of complete batches.
        possible=set()
        witnesses=[]
        for lo,hi in combinations(edges,2):
            gs=restrict(lo,hi)
            for t,w in v.items():
                hits=[j for j,g in enumerate(gs) if len(g)>=2 and sum(w[i] for i in g)==w[n+j]]
                possible.update(j for j in hits if baseline[j]=='>')
                if len({w[n+j] for j in hits})>=2:
                    possible.add('different')
                    witnesses.append((lo+1,hi,t,[(j+1,w[n+j]) for j in hits]))
        if witnesses: print('distinct windows O inclusive, table, R and amount',kind,witnesses)
        if possible: print('CEILING',kind,sorted(map(str,possible)),'zero-based R')
    for name,gs in rules.items():
        c=score(gs)
        c['changed']=int(tuple(gs)!=groups)
        if name in spans:
            lo,hi=spans[name]
            c['faceSum']=int(any(sum(w[lo:hi])==sum(w[n:]) for w in v.values()))
        for key in [cat,tier+'-'+cat,'all']:
            stats.setdefault((key,name),Counter()).update(c)
        print(name,' '.join(str(len(g))+classify(g,j) for j,g in enumerate(gs)),
              *[x for x in ('different','differentMerged','allR','faceSum') if c[x]])
print('\nCOHORT',cohort)
assert list(sorted(cohort.values()))==[2,5,21,40]
assert [stats['unequal','whole'][x] for x in ('M=','M>','M<','M?')]==[8,11,8,1]
for key in ('base-unequal','ellipsis-unequal','equal','all','unequal'):
    print('\n',key)
    cols='changed M= M> M< M? S= S> S< X- overM= overM> overM< overS= overS> overS< overX- hitM= different differentMerged allR faceSum'.split()
    print('rule',*cols)
    for name in rules:
        c=stats[key,name]
        print(name,*[c[x] if x!='faceSum' or name in spans else 'NA' for x in cols])

