"""python boundary117.py proto_elamite.atf. Table definitions and field rules adapted from release116 columns.py."""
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
            return 0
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
for t in tables:
    if 'N01' in t:
        t['N02'] = t['N01']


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

def mapping(items,dst):
    # All assignments of distinct source items to indexed bins. Cache residuals.
    items=sorted(items,key=lambda x:-x[1])
    @lru_cache(None)
    def solve(i,left):
        if i==len(items): return (int(not any(left)),())
        if sum(v>0 for v in left)>len(items)-i: return (0,())
        total=0
        first=()
        for j,v in enumerate(left):
            if v>=items[i][1]:
                rem=list(left)
                rem[j]-=items[i][1]
                n,f=solve(i+1,tuple(rem))
                if n and not total: first=(j+1,)+f
                total+=n
        return total,first
    n,f=solve(0,tuple(dst))
    return n,dict(zip([x for x,v in items],f))

def categories(rows,v,k):
    hits=[]
    dst=v[k:]
    n,f=mapping([(r[0],x) for r,x in zip(rows[:k],v)],dst)
    print(' assignments by row',n,f)
    if n: hits.append('row')
    for pool in (False,True):
        def norm(x):
            return 'M054' if pool and x=='M003~b' else x
        labels=[norm(terminal(r[2],False)) for r in rows]
        src=Counter()
        goal=Counter()
        for a,x in zip(labels[:k],v): src[a]+=x
        for a,x in zip(labels[k:],dst): goal[a]+=x
        prefix='pool-' if pool else ''
        print(' ',prefix+'groups',[(a,fmt(src[a]),fmt(goal[a])) for a in sorted(src.keys()|goal.keys())])
        if '-' not in labels and src==goal: hits.append(prefix+'group')
        if not pool and '-' not in src:
            n,f=mapping(list(src.items()),dst)
            print(' assignments by terminal category',n,f)
            if n: hits.append('map')
        for mode in ['end','token']:
            sets=[{a} if mode=='end' else set(map(norm,tokens(r[2]))) for a,r in zip(labels[k:],rows[k:])]
            pred=[0]*len(dst)
            for a,x in src.items():
                js=[j for j,s in enumerate(sets) if a!='-' and a in s]
                if len(js)==1: pred[js[0]]+=x
            print(' ',prefix+mode,'pred',*map(fmt,pred),'hits',sum(a==b for a,b in zip(pred,dst)),'unassigned',fmt(sum(src.values())-sum(pred)))
            if tuple(pred)==dst: hits.append(prefix+mode)
    return hits

def layout(events):
    tags=set()
    for _,l in events:
        if l.startswith('@'): tags.add('@')
        if l.startswith('$'): tags.add('$')
        if l.startswith('noamount'): tags.add('intervening'); continue
        for tag,pat in [('column','^@column'),('damage','broken|missing'),('blank','blank|space'),('seal','seal'),('rotation','rotat|turn|inver|degree'),('ruling','rul|divid|horizontal'),('design','design')]:
            if re.search(pat,l,re.I): tags.add(tag)
    if tags-{'intervening'}: tags.add('marked')
    return tags

stats=defaultdict(set)
cuts=Counter()
markers=Counter()
def add(group,key):
    stats[group].add(key)

raw=Path(sys.argv[1]).read_bytes()
print('SHA256',digest(raw))
assert digest(raw)==EXPECTED
blocks=re.split('(?m)^&',raw.decode())[1:]
print('O + first j R fields vs remaining R. Indices L are block lines starting & at 1. N02=N01, units 1/120 N01 internally.')
print('Every raw cut including singletons. Multi requires >=2 readable targets, >=1 readable O and for mixed >=1 readable early R.')
print('Strict = no unreadable amount or broken/missing $ notice. Empty amounts excluded as in columns.py. Editorial flags retained in raw witnesses.')
print('Map destinations numbered from one. Group compares terminal aggregates. End/token require unique destination. Pool merges M003~b with M054.')
for b in blocks:
    key=b.split()[0]
    data=parse(b)
    if not data: continue
    o,r,marks,gaps=data
    add('numbered',key)
    bad=[x for x in o+r if not readable(x)]
    rows=[x for x in o+r if readable(x)]
    m=sum(map(readable,o))
    print('\nRECORD',key,'O R',len(o),len(r),'readable',m,len(rows)-m,'bad',bad,'gaps',gaps)
    if not r: continue
    if o: add('both amount',key)
    options={}
    for name,t in zip(names,tables):
        v=tuple(value(x[3],t) for x in rows)
        if v and min(v)>0: options.setdefault(v,[]).append(name)
    tier=('other' if any(x[3]!='[...]' for x in bad) else 'ellipsis') if bad else 'complete'
    if gaps: tier+='-damage'
    strict=tier=='complete'
    print(' tier',tier,'tables',list(options.values()),'marks',marks)
    for j in range(len(r)):
        kind='mixed' if j else 'whole'
        k=m+sum(map(readable,r[:j]))
        h=len(rows)-k
        events=[e for e in marks if (r[j-1][0] if j else (o[-1][0] if o else 0))<e[0]<r[j][0]]
        tags=layout(events)
        cuts[kind,'raw']+=1
        if j: markers.update(tags)
        valid=m>0 and (not j or k>m) and h>=1
        multi=valid and h>=2
        print(' cut',j,'before L',r[j][0],'tags',sorted(tags),'readable early/late',k-m,h,'eligible',valid)
        if multi: add(kind+' readable multi',key)
        if not valid or not options: continue
        modes=[kind]
        if j: modes+=sorted(tags or {'none'})
        if j and 'marked' not in tags: modes+=['unmarked']
        strata=['all',tier]
        if not bad: strata+=['noBad']
        def count(outcome):
            for s in strata:
                for mode in modes:
                    add((s,mode,outcome),key)
                    cuts[s,mode,outcome]+=1
        if multi: count('eligible')
        results=set()
        for v,ts in options.items():
            a,p,z=sum(v[:m]),sum(v[m:k]),sum(v[k:])
            delta=a+p-z
            print('  ',','.join(ts),'O early late delta',*map(fmt,[a,p,z,delta]))
            if delta: continue
            print('WITNESS',key,kind,j,'multi' if multi else 'single',tier,ts,'events',events)
            print(' O',o,'\n early',r[:j],'\n late',r[j:])
            print(' readable values',*map(fmt,v[:k]),'=>',*map(fmt,v[k:]))
            print(' omitted source/target lines',*[ [x[0] for x in part if not readable(x)] for part in [o+r[:j],r[j:]] ])
            omitted=[sum(not readable(x) for x in part) for part in (o+r[:j],r[j:])]
            if any(omitted):
                print(' positive missing amounts alone:', 'cannot balance' if min(omitted)==0 else 'would require equal omitted sums', 'additional damage notices',len(gaps))
            hits=categories(rows,v,k) if multi else []
            print(' full constraints',hits)
            results.update(['mass' if multi else 'single']+hits)
        for outcome in sorted(results): count(outcome)
print('\nSUMMARY records',len(blocks),'raw cuts',cuts['whole','raw'],cuts['mixed','raw'],'internal markers',markers)
for g in ('numbered','both amount','whole readable multi','mixed readable multi'): print(g,len(stats[g]))
assert len(stats['numbered'])==613
outcomes='eligible mass row map group end token pool-group pool-end pool-token single'.split()
print('records/cuts, union across tables. single = separate single-target mass hits.',*outcomes)
for s in sorted({g[0] for g in stats if isinstance(g,tuple)}):
    for mode in sorted({g[1] for g in stats if isinstance(g,tuple) and g[0]==s}):
        print(s,mode,*[str(len(stats[s,mode,x]))+'/'+str(cuts[s,mode,x]) for x in outcomes])
    for x in outcomes[1:-1]:
        w=stats[s,'whole',x]
        t=stats[s,'mixed',x]
        if w or t: print(s,x,'whole',sorted(w),'mixed',sorted(t),'union',len(w|t),'gain',sorted(t-w),'marked gain',sorted(stats[s,'marked',x]-w))

    common=stats[s,'mixed','eligible'] & stats[s,'whole','eligible']
    print(s,'paired eligible',len(common),'whole mass',sorted(common & stats[s,'whole','mass']),'mixed mass',sorted(common & stats[s,'mixed','mass']))
