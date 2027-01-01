"""python residual117.py ../starter_data/proto_elamite.atf"""
import sys,re,hashlib
from collections import Counter
from itertools import product,groupby
from pathlib import Path

raw=Path(sys.argv[1]).read_bytes()
blocks={b.split()[0]:b for b in re.split(r'(?m)^&',raw.decode('utf-8-sig'))[1:]}
print(len(blocks),hashlib.sha256(raw).hexdigest())
def rows(b):
    side=None
    for l in map(str.strip,b.splitlines()):
        if l.startswith('@column'):
            if side and side.startswith('R'): side='R'+l.split()[-1]+'.'
        elif l.startswith('@'):
            side={'@obverse':'O','@reverse':'R'}.get(l.split()[0])
        elif side and re.match(r'^\d',l):
            n,_,body=l.partition(' ')
            a,c,q=body.partition(',')
            if not c:
                m=re.search(r'(?<!\S)\[?(?:\d+|n)\([Nn]',body)
                if not m: continue
                a,q=body[:m.start()],body[m.start():]
            if not q.strip(): continue
            t=(re.sub(r'[#!?\[\]]','',a).split() or ['?'])[-1]
            yield side+n.rstrip('.'), t if re.fullmatch(r'M\d+\S*',t) else '?',q.strip()
def val(q,r):
    if not re.fullmatch(r'(?:\d+\(N(?:01|02|14)\)[#?!]*\s*)+',q): return None
    return sum(int(n)*(r if k=='14' else 1) for n,k in re.findall(r'(\d+)\(N(\d+)\)',q))
db={p:list(rows(b)) for p,b in blocks.items()}
p0='P008689'
A,B,C,D,E,F,U='M346 M269~c M006 M263 M206~d M038~e ?'.split()
for row in db[p0]: print(*row)
print('Other records, terminal fields including damaged amounts; sequence tests within face, ignoring column breaks and lacuna notices. * matches any one field.')
for family in (False,True):
    def norm(x): return x.split('~')[0] if family else x
    print('base' if family else 'exact')
    for face,pat in [('O',[E,A]),('O',[E,A,E,A]),('O',[A,B,C]),('O',[B,C,E,'M263~a']),('R',[E,A,F,A]),('R',[A,B,'*',D,E]),('R',[A,B]),('R',[D,E]),('R',[A,B,C,D,E])]:
        pat=list(map(norm,pat))
        found=[]
        for p,rs in db.items():
            if p==p0: continue
            seq=[norm(t) for i,t,q in rs if i.startswith(face)]
            if any(all(x=='*' or x==y for x,y in zip(pat,seq[j:])) for j in range(len(seq)-len(pat)+1)): found.append(p)
        print(face,*pat,len(found),*found)
    for keys in [[E,A],[E,'M263~a'],[A,B,D,E],[E,F],[C,A],[C,B],['M263~a',D]]:
        found=[]
        for p,rs in db.items():
            if p==p0: continue
            if set(map(norm,keys)) <= {norm(t) for i,t,q in rs}:
                if keys==['M263~a',D] and family: continue
                if keys==['M263~a',D] and not any(i.startswith('R') and t==D for i,t,q in rs): continue
                found.append(p)
        print('co-terminal',*keys,len(found),*found)
        if len(found)<=10:
            for p in found: print(p,[(i,t,q) for i,t,q in db[p] if norm(t) in map(norm,keys)])
print('Other explicit multi-column readable grand equalities, N01/N02/N14 only; N02=1, omissions shown')
for p,rs in db.items():
    if p==p0 or blocks[p].partition('@reverse')[2].count('@column')<2: continue
    for r in (10,6):
        parts=[[val(q,r) for i,t,q in rs if i.startswith(k)] for k in ('O','R1.','R2.')]
        if not all(parts) or sum(map(len,parts))!=len(rs) or None in parts[-1]: continue
        a,b,c=[sum(x for x in part if x is not None) for part in parts]
        if a+b==c: print(p,r,a,b,c,'missing/unsupported',sum(part.count(None) for part in parts),rs[-len(parts[-1]):])

# Each known terminal class indivisible. Gaps are positive integers.
# delta for a shared destination can be split in every positive way.
def solve(rem,i,j):
    if any(v for k,v in enumerate(rem) if k not in (i,j)): return
    if i==j:
        for x in range(1,rem[i]): yield x,rem[i]-x
    elif min(rem[i],rem[j])>0: yield rem[i],rem[j]
for r in (10,6):
    src=[(i,t,val(q,r)) for i,t,q in db[p0][:-5]]
    dst=[val(q,r) for i,t,q in db[p0][-5:]]
    assert [(i,t) for i,t,v in src if v is None]==[('O21','M263~a'),('R1.2',E)]
    totals=Counter()
    for i,t,v in src:
        if v is not None: totals[t]+=v
    print('radix',r,totals,'O,R1',*[sum(v for i,t,v in src if i.startswith(k) and v is not None) for k in ('O','R')],'targets',dst,'required x+y',sum(dst)-sum(totals.values()))
    print('movable contiguous readable targets balancing readable complement, mass only')
    seq=src+[(i,t,val(q,r)) for i,t,q in db[p0][-5:]]
    for l in range(len(seq)):
        for h in range(l+1,len(seq)+1):
            vs=[v for i,t,v in seq[l:h]]
            if None not in vs and sum(vs)*2==sum(v for i,t,v in seq if v is not None): print(seq[l][0],seq[h-1][0])
    print('Free whole classes in order',A,B,C,F,U,E,'M263~a; 01234=R2 slots, 5=outside. y follows E. Outside gap = unconstrained.')
    counts=Counter()
    for z in product(range(6),repeat=7):
        rem=dst+[0]
        for k,t in zip(z,(A,B,C,F,U,E)): rem[k]-=totals[t]
        if min(rem[:5])<0: continue
        i,j=z[-1],z[-2]
        if 5 in (i,j):
            if any(v for k,v in enumerate(rem[:5]) if k not in (i,j)): continue
            if any(rem[k]<=0 for k in (i,j) if k!=5): continue
            pairs=[tuple(rem[k] if k!=5 else '?' for k in (i,j))]
        else: pairs=solve(rem[:5],i,j)
        for pair in pairs:
            counts[z.count(5)]+=1
            print('whole',''.join(map(str,z)),pair)
    print('whole solutions by outside classes',counts)
    def subsets(t):
        d=Counter({(0,0):1})
        for i,k,v in src:
            if k==t and v is not None:
                d+=Counter({(s+v,n+1):w for (s,n),w in d.items()})
        return d
    profile=Counter()
    for z in product(range(6),repeat=3):
        rem=dst+[0]
        for k,t in zip(z,(C,F,U)): rem[k]-=totals[t]
        if rem[2]!=0 or min(rem[:5])<0: continue
        for (a,na),wa in subsets(A).items():
            if totals[A]-a!=rem[0]: continue
            for (b,nb),wb in subsets(B).items():
                if totals[B]-b!=rem[1]: continue
                for (e,ne),we in subsets(E).items():
                    x,y=rem[3],rem[4]-totals[E]+e
                    if min(x,y)<0: continue
                    profile[na+nb+ne+z.count(5),z,x or None,y or None]+=wa*wb*we
    print('Anchored subsets. z=M006?, M038~e, R1.1 destinations. None=outside gap, unconstrained.')
    for mask in product((True,False),repeat=2):
        dist=Counter()
        for (n,z,x,y),w in profile.items():
            if (bool(x),bool(y))==mask: dist[n]+=w
        print('gaps inside',mask,'by readable rows outside',sorted(dist.items()))
        for (n,z,x,y),w in profile.items():
            if (bool(x),bool(y))==mask and n==min(dist): print('min',n,z,x,y,'ways',w)
    for z in sorted({k[1] for k in profile}):
        for x in sorted({k[2] for k in profile if k[1]==z and k[2]}):
            ys=sorted({j for n,h,i,j in profile if h==z and i==x and j})
            if ys: print('possible z x y',z,x,ys)
    print('7,6 by outside count and z',[(n,z,w) for (n,z,x,y),w in profile.items() if (x,y)==(7,6)])
    print('unit M346',[i for i,t,v in src if t==A and v==1])
    print('contiguous excluded runs, both gaps inside')
    for l in range(len(src)):
        for h in range(l+1,len(src)+1):
            if any(v is None for i,t,v in src[l:h]): break
            kept=src[:l]+src[h:]
            loose=[(i,v) for i,t,v in kept if t in (C,F,U)]
            for z in product(range(5),repeat=len(loose)):
                rem=dst.copy()
                for i,t,v in kept:
                    if t in (A,B,E) and v is not None: rem[[A,B,C,D,E].index(t)]-=v
                for k,(i,v) in zip(z,loose): rem[k]-=v
                if rem[:3]==[0,0,0] and min(rem[3:])>0: print('run',src[l][0],src[h-1][0],loose,z,rem[3:])

