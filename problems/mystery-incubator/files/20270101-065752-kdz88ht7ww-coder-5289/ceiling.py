"""Run with Python 3 and one ATF path. Integer units of 1/120."""
import sys, re, hashlib
from pathlib import Path
from itertools import product
from collections import Counter

def digest(x):
    return hashlib.sha256(x).hexdigest()
EXPECTED = '43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'

def table(keys, values):
    return dict(zip(('N' + k for k in keys.split()), values))
S = table('08A 01 14 34 48 45', [60, 120, 1200, 7200, 72000, 432000])
D = table('01 14 23 51 51G 54G', [120, 1200, 7200, 72000, 72000, 432000])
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
    """Adapted from draft110/order.py. Replicate ledger109 field extraction and retrospective split."""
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
        if o and r:
            yield (key.decode(), len(o), o + r)
    if len(seen) != 1016:
        raise ValueError('Unexpected split')



from math import gcd

def frontier(v, stock=False, cap=False, locks=None):
    # At equal stock more receipts dominate all future continuations.
    states={0:(0,'')}
    for i,x in enumerate(v):
        new={}
        for b,(a,w) in states.items():
            for k in (locks or {}).get(i,'IDR'):
                if stock and k=='D' and b<x: continue
                if cap and k=='R' and a<x: continue
                t=b+{'I':x,'D':-x,'R':0}[k]
                h=a+x*(k=='I')
                if t not in new or new[t][0]<h: new[t]=(h,w+k)
        states=new
    return states

def free(v):
    m=len(v)//2
    l,r=frontier(v[:m]),frontier(v[m:])
    return max((a+r[-b][0],w+r[-b][1]) for b,(a,w) in l.items() if -b in r)

def subset(v,locks=None):
    # Enumerate receipt positions. Bits of W encode legal total withdrawals.
    L=max(v)
    half=sum(v)//2
    if L>half:return None
    suffix=[sum(v[i:]) for i in range(len(v)+1)]
    def walk(i,A,S,W,history):
        if A>half or A+suffix[i]<L or not W:return
        if i==len(v):
            if W>>A&1:
                y=A
                word=''
                for x,old,choices in reversed(history):
                    if choices=='I': k='I'
                    elif 'R' in choices and old>>y&1:k='R'
                    else:
                        assert 'D' in choices and y>=x and old>>(y-x)&1
                        k='D'
                        y-=x
                    word=k+word
                assert y==0
                return word
            return
        x=v[i]
        roles=(locks or {}).get(i,'IDR')
        if 'I' in roles:
            ans=walk(i+1,A+x,S|(S<<x),W,history+[(x,W,'I')])
            if ans:return ans
        canR='R' in roles and S>>x&1
        U=W if canR else 0
        if 'D' in roles:U|=(W<<x)&((1<<(A+1))-1)
        if U:return walk(i+1,A,S,U,history+[(x,W,('R' if canR else '')+('D' if 'D' in roles else ''))])
    return walk(0,0,1,1,[])

def replay(v,w,d=False):
    a=b=0
    sums={0:()}
    notes=[]
    for i,(x,k) in enumerate(zip(v,w),1):
        if k=='I':
            a+=x
            for s,z in list(sums.items()):sums.setdefault(s+x,z+(i,))
        elif k=='D':b+=x
        else:
            assert x<=a and (not d or x in sums)
            notes.append((i,x,a,a-b,sums.get(x)))
        assert a>=b
    assert a==b and len(w)==len(v)
    return notes

raw=Path(sys.argv[1]).read_bytes()
if digest(raw)!=EXPECTED or not __debug__:sys.exit('Check digest and enable assertions')
groups={}
focus={'P009196','P009526','P009341'}
nv=0
for p,m,rows in sorted(records(raw)):
    vectors={}
    for name,t in zip('S D B C B# C#'.split(),tables):
        a=tuple(value(q,t) for _,q in rows)
        if min(a)>0:
            g=gcd(*a)
            vectors.setdefault(tuple(x//g for x in a),[]).append(name+'*'+str(g))
    for v,names in vectors.items():
        nv+=1
        L=max(v)
        E,w=free(v)
        F=E>=L
        e=frontier(v,True,True).get(0) if F else None
        d=subset(v)
        assert not d or e
        if e:replay(v,e[1])
        if d:replay(v,d,True)
        def fmt(z):return z[:m]+'/'+z[m:] if z else '-'
        print(p,','.join(names),v[:m],v[m:],'L',L,'E',E,fmt(w),'e',e[0] if e else '-',fmt(e and e[1]),'d',fmt(d))
        grade=4 if d else 3 if e else 2 if F else 1 if sum(v)>=2*L else 0
        groups[p]=(m<len(v)-1,max(grade,groups.get(p,(0,-1))[1]))
        if F:
            forced={i:'I' for i,x in enumerate(v) if x>sum(v[:i])}
            H=frontier(v,locks=forced).get(0,(-1,''))[0]
            assert (H>=L)==bool(e)
            if not e:print('forced positions',[i+1 for i in forced],'forced equal max',H)
        if grade==2:
            print('exception',p,'stock only',frontier(v,True)[0], 'report only',frontier(v,False,True).get(0))
        if p in focus and F:
            if p=='P009341':
                # Backwards stock feasibility suffices to filter reverse words.
                tails=[]
                for tail in product('IDR',repeat=6):
                    if tail[0]!='R':continue
                    b=0
                    for x,k in zip(v[m:][::-1],tail[::-1]):
                        b+=x*((k=='D')-(k=='I'))
                        if b<0:break
                    else:
                        if b<=sum(v[:m]) and frontier(v,True,True,dict(enumerate(tail,m))).get(0):
                            tails.append(''.join(tail))
                print('all e tails r1=R',tails)
            for rule in 'ed':
                for tail in product('IDR',repeat=3 if p=='P009341' else 2):
                    ix=[0,3,5] if len(tail)==3 else [0,1]
                    locks={m+j:k for j,k in zip(ix,tail)}
                    z=frontier(v,True,True,locks).get(0)
                    if not z:continue
                    u=z[1] if rule=='e' else subset(v,locks)
                    if u:print('locked',p,rule,''.join(tail),fmt(u),replay(v,u,rule=='d'))
print('vectors',nv)
for group in [False,True,None]:
    ids={p:k for p,(b,k) in groups.items() if group in (None,b)}
    print('multi',group,len(ids),'free e d',*[sum(k>=j for k in ids.values()) for j in (2,3,4)])
    for j,label in enumerate(['dominant','gap','sequence','e-only','d']):
        hit=sorted(p for p,k in ids.items() if k==j)
        print(label,len(hit),*hit)

assert len(groups)==98 and nv==136
assert [sum(k>=j for _,k in groups.values()) for j in (2,3,4)]==[64,62,48]
v=(3,2,4,3)
assert frontier(v,locks={0:'I'})[0][0]==6 and 0 not in frontier(v,True,True)
print('Forced test counterexample',v,'IDDI')
