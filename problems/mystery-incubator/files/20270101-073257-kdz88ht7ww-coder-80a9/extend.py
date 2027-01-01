"""python -B extend.py ../starter_data/proto_elamite.atf > results.txt"""
import re
from collections import Counter
from math import factorial, prod
import partial as p  # verifies positional input digest and supplies corrected D

faces = ('@obverse','@reverse')
def vectors(fields):
    for name,t in zip('S D B C B# C#'.split(),p.tables):
        v = tuple(p.value(q,t) for a,q in fields)
        if v and min(v)>0:
            yield name,v

# Use release114 itself for baseline and split validation.
base = {k:(n,dict(vectors(f))) for k,n,f in p.records(p.raw) if dict(vectors(f))}
assert len(base)==98
samples = {'ellipsis':[], 'bare-n':[], 'partial':[]}
seen=set()
checked=set()
for block in re.split(b'(?m)^&',p.raw)[1:]:
    key=block.split()[0]
    if int(p.digest(key)[:8],16)%100>=65 or key in (b'P008212',b'P009204'):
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
    reverse=[p.tokens(a) for a,q in f[n:]]
    ends=[p.terminal(a,False) for a,q in f[:n]]
    links=[tuple(j for j,r in enumerate(reverse) if x!='-' and x in r) for x in ends]
    return tuple(tuple(i for i,b in enumerate(links) if b==(j,)) for j in range(len(reverse)))


from itertools import permutations, combinations
from math import comb
from functools import cache

def large_o(w,n,sizes):
    # One scale. Count intersections of hit events by drawing disjoint
    # multisets with binomial weights. Unconstrained groups fill freely.
    vals,counts=zip(*sorted(Counter(w[:n]).items(),reverse=True))
    events=sorted((s,w[n+j]) for j,s in enumerate(sizes) if s)
    def draws(pool,s,target,i=0):
        if not s:
            if not target:
                yield pool,1
            return
        if i==len(vals) or target<s*vals[-1] or target>s*vals[i]:
            return
        for b in range(min(s,pool[i],target//vals[i])+1):
            rem=pool[:i]+(pool[i]-b,)+pool[i+1:]
            for rest,x in draws(rem,s-b,target-b*vals[i],i+1):
                yield rest,x*comb(pool[i],b)
    @cache
    def joint(pool,required):
        if not required:
            return 1
        (s,t),*tail=required
        return sum(x*joint(rest,tuple(tail)) for rest,x in draws(pool,s,t))
    hist=Counter()
    for h in range(len(events)+1):
        for subset in combinations(events,h):
            left=n-sum(s for s,t in subset)
            ways=joint(counts,subset)*factorial(left)//factorial(n-sum(sizes))
            ways//=prod(map(factorial,sizes))//prod(factorial(s) for s,t in subset)
            # Expand (z-1)^h for this subset.
            for j in range(h+1):
                hist[j]+=ways*comb(h,j)*(-1)**(h-j)
    joint.cache_clear()
    assert min(hist.values())>=0
    return +hist

def laws(groups,v,n):
    sizes=tuple(map(len,groups))
    m=len(groups)
    active=[g for g in groups if g]
    oways=factorial(n)//factorial(n-sum(sizes))//prod(map(factorial,sizes))
    if oways<=150000:
        oh=Counter(p.evaluate(g,v,n)[1] for g in p.assignments(tuple(range(n)),sizes))
        if len(v)==1:
            assert oh==large_o(next(iter(v.values())),n,sizes)
    else:
        assert len(v)==1
        oh=large_o(next(iter(v.values())),n,sizes)
    rh=Counter()
    for perm in permutations(range(m),len(active)):
        g=[()]*m
        for j,a in zip(perm,active):
            g[j]=a
        rh[p.evaluate(g,v,n)[1]]+=factorial(m-len(active))
    obs=p.evaluate(groups,v,n)[1]
    assert sum(oh.values())==oways and sum(rh.values())==factorial(m) and oh[obs] and rh[obs]
    return oh,rh

print('SHA256',p.EXPECTED,'split',len(seen),'baseline excluded',len(checked),'D',p.D)
print('Units 1/120 N01. O and R indices count retained fields. OMIT marks dropped amount fields.')
for tier,rows in samples.items():
    cases=[]
    for k,n,f,v,audit in sorted(rows):
        m=len(f)-n
        eq=[t for t,w in v.items() if sum(w[:n])==sum(w[n:])]
        print('\nCASE',tier,k,'O',n,'R',m,'equal',eq,'totals',[(t,sum(w[:n]),sum(w[n:])) for t,w in v.items()])
        for line in audit:
            print(' ',*line)
        if m<2:
            print(' excluded single reverse')
            continue
        groups=groups_for(n,f)
        merged=tuple(g if len(g)>=2 else () for g in groups)
        good=p.matches(groups,v,n)
        obs=p.evaluate(groups,v,n)
        for j,g in enumerate(groups):
            if g:
                print(' PRED',k,'R'+str(j+1),'O',p.ids(g),'merged' if len(g)>=2 else 'singleton',
                      'hit',[t for t in good if j in good[t]],
                      *[f'{t}={sum(w[i] for i in g)}/{w[n+j]}' for t,w in v.items()])
        print(' scores',obs,'sizes',tuple(map(len,groups)))
        hist=laws(merged,v,n) if any(merged) else (Counter({0:1}),)*2
        if any(merged):
            for side,h in zip('OR',hist):
                p.report(k+' '+side,[h],obs[1])
        cases.append((k,bool(eq),m,sum(map(bool,groups)),obs[0],sum(map(bool,merged)),obs[1],hist))
    print('\nTIER',tier,len(rows),'multi',len(cases),'single',len(rows)-len(cases))
    for label,sample in [('all',cases),('unequal',[c for c in cases if not c[1]])]:
        print('SUMMARY',tier,label,len(sample),'R',sum(c[2] for c in sample),
              'all preds/hits, merged preds/hits',*[sum(c[i] for c in sample) for i in range(3,7)],
              'merged tablets',[c[0] for c in sample if c[5]])
        for i,side in enumerate('OR'):
            p.report(tier+' '+label+' '+side,[c[7][i] for c in sample],sum(c[6] for c in sample))
    if tier=='ellipsis':
        for drop in ('P008233','P008315'):
            sample=[c for c in cases if c[0]!=drop]
            for i,side in enumerate('OR'):
                p.report('minus '+drop+' '+side,[c[7][i] for c in sample],sum(c[6] for c in sample))
