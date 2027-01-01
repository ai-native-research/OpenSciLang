"""python broad116.py proto_elamite.atf
Fixed exclusion list from release115 extend.base and samples['ellipsis']
with >=2 retained reverse fields (26 + 42). No numeral decoding.
"""
import hashlib,re,sys
from collections import Counter,defaultdict
from fractions import Fraction
from pathlib import Path

prior=set("""P008020 P008035 P008100 P008142 P008149 P008156 P008163 P008215 P008223 P008233 P008238 P008240 P008259 P008295 P008303 P008315 P008319 P008344 P008355 P008371 P008403 P008427 P008432 P008454 P008477 P008518 P008537 P008544 P008631 P008688 P008740 P008742 P008765 P008790 P008839 P008881 P008905 P008906 P008917 P008920 P008930 P008931 P008933 P008957 P008961 P008974 P008975 P008977 P008984 P009018 P009028 P009041 P009103 P009196 P009208 P009255 P009278 P009290 P009307 P009333 P009341 P009365 P009376 P009381 P009524 P009526 P368490 P368493""".split())
raw=Path(sys.argv[1]).read_bytes()
print('SHA256',hashlib.sha256(raw).hexdigest())
blocks=re.split(r'(?m)^&',raw.decode('utf8'))[1:]
data={b.split()[0]:b for b in blocks}
assert len(data)==len(blocks)==1597 and len(prior)==68 and prior<=data.keys()
print('excluded',*sorted(prior))
faces=('@obverse','@reverse')

def parse(block,mode,clean):
    rows={s:[] for s in faces}
    side=None
    for i,l in enumerate(block.splitlines(),1):
        l=l.strip()
        if l.startswith(('@','$')):
            if l.startswith('@') and not l.startswith('@column'):
                side=l.split()[0]
            if mode=='strict' and side in rows:
                rows[side].append((i,()))
        if side not in rows or not re.match(r'^\d',l): continue
        body=l.partition(' ')[2]
        a,c,q=body.partition(',')
        if not c:
            m=re.search(r'(?<!\S)\[?(?:\d+|n)\([Nn]',body)
            if m: a,q=body[:m.start()],body[m.start():]
        if not q.strip() and mode!='allrows':
            if mode=='strict': rows[side].append((i,()))
            continue
        words=a.split()
        if side==faces[0]: words=words[-1:]
        tokens=tuple(t for w in words if not (clean and re.search(r'[\[\]]',w))
                     if re.fullmatch(r'M\d+\S*',t:=re.sub(r'[#!?\[\]]','',w)))
        if tokens or mode!='compressed': rows[side].append((i,tokens))
    return tuple(rows.values())

def edges(rows):
    for (i,a),(j,b) in zip(rows,rows[1:]):
        for x in sorted(set(a)):
            for y in sorted(set(b)):
                if x!=y: yield (x,y),(i,j)

def score(motifs,r):
    forward=[(pair,loc) for pair,loc in edges(r) if pair in motifs]
    back=[(pair,loc) for pair,loc in edges(r) if pair[::-1] in motifs]
    return forward,back

def report(name,counts):
    f=sum(a for a,b in counts.values())
    b=sum(b for a,b in counts.values())
    net={k:a-b for k,(a,b) in counts.items() if a!=b}
    d=Counter({0:1})
    for v in net.values():
        h=Counter()
        for x,n in d.items():
            h[x+v]+=n
            h[x-v]+=n
        d=h
    # Zero nets multiply numerator and denominator by the same power of two.
    assert sum(d.values())==2**len(net) and d[f-b]
    p=Fraction(sum(n for x,n in d.items() if x>=f-b),sum(d.values()))
    print(name,'F B diff',f,b,f-b,'matched tablets',sum(bool(a+b) for a,b in counts.values()),
          'informative',len(net),net,'upper',p,float(p),'law',dict(sorted(d.items())))

both={k for k,b in data.items() if all(s in b for s in faces)}
def has_rows(block):
    side=None
    seen=set()
    for line in block.splitlines():
        l=line.strip()
        if l.startswith('@') and not l.startswith('@column'): side=l.split()[0]
        if l and l[0].isdigit(): seen.add(side)
    return set(faces)<=seen
numbered={k for k in both if has_rows(data[k])}
print('records',len(data),'both directives',len(both),'both numbered',len(numbered))
assert prior<=both
new=sorted(both-prior)
print('new both directives',len(new),'numbered',len(numbered-prior))

def run(mode,clean=False):
    print('\nMODE',mode,'remove bracket-bearing words',clean)
    tab={k:parse(data[k],mode,clean) for k in sorted(both)}
    starts={}
    for k,(o,r) in tab.items():
        loc=defaultdict(list)
        for pair,ij in edges(o): loc[pair].append(ij)
        starts[k]=loc
    local={k:{p for p,v in d.items() if len(v)>=2} for k,d in starts.items()}
    old=set().union(*(local[k] for k in prior))
    support=Counter(p for k in new if k in numbered for p in local[k])
    common=Counter(p for k in new if k in numbered for p in starts[k])
    print('new with M on both',sum(all(any(t for i,t in side) for side in tab[k]) for k in new if k in numbered),
          'with >=2 M-bearing R rows and M on O',sum(any(t for i,t in tab[k][0]) and sum(bool(t) for i,t in tab[k][1])>=2 for k in new if k in numbered),
          'local repeated tablets',sum(bool(local[k]) for k in new if k in numbered),
          'pairs',sum(len(local[k]) for k in new if k in numbered),'prior vocabulary',len(old))
    results=defaultdict(dict)
    for k in new:
        if k not in numbered: continue
        o,r=tab[k]
        other={p for p,n in support.items() if n>int(k in numbered and p in local[k])}
        widespread={p for p,n in common.items() if n-int(k in numbered and p in starts[k])>=2}
        for name,m in [('local',local[k]),('prior_to_new',old),('other_new',other),
                       ('common_other',widespread),('other_absent_local_O',other-starts[k].keys()),
                       ('absent_either',other-starts[k].keys()-{p[::-1] for p in starts[k]}),
                       ('local_only',local[k]-other-{p[::-1] for p in other})]:
            f,b=score(m,r)
            rf,rb=score(m,r[::-1])
            assert (len(f),len(b))==(len(rb),len(rf))
            results[name][k]=(len(f),len(b))
            if name=='local' and m:
                print(k,'O',[(p,starts[k][p]) for p in sorted(m)],'R',[(i,t) for i,t in r if t])
            if f or b: print(name,k,'F',f,'B',b)
    results['drop_two']={k:v for k,v in results['local'].items() if k not in ('P008294','P008310')}
    for name,c in results.items(): report(name,c)

for mode in ('broad','strict','compressed','allrows'): run(mode)
for mode in ('broad','strict'): run(mode,True)

