"""Run python endings.py path/to/proto_elamite.atf (Python 3.9+)."""
import sys,re,hashlib
from pathlib import Path
from collections import Counter,defaultdict
from itertools import groupby,product
from typing import NamedTuple
raw=Path(sys.argv[1]).read_bytes()
print('sha256',hashlib.sha256(raw).hexdigest())
Q=('M009','M206~g','M102~e','M309~a')
P=(1,1,2,1)
target='P008295'
def clean(s): return re.sub(r'[#?!\[\]]','',s)
class Row(NamedTuple):
    side:str
    segment:int
    num:str
    label:str
    amount:str
    @property
    def sign(self): return clean(self.label)
    @property
    def unit(self):
        m=re.fullmatch(r'(\d+)\(N01\)',clean(self.amount))
        return int(m[1]) if m else None
def parse(b):
    side='none'
    seg=0
    for l in b.splitlines()[1:]:
        l=l.strip()
        if l.startswith(('@','$')):
            seg+=1
            if l.startswith('@') and not l.startswith('@column'): side=l.split()[0][1:]
        elif l and l[0].isdigit():
            n,_,body=l.partition(' ')
            a,c,q=body.partition(',')
            if not c:
                m=re.search(r'(?<!\S)\[?\d+\(N',body)
                if m:a,q=body[:m.start()],body[m.start():]
            yield Row(side,seg,n,a.strip(),q.strip())
blocks=re.split(r'(?m)^&',raw.decode('utf8'))[1:]
docs=[(b.split()[0],list(parse(b))) for b in blocks]
print('all blocks',len(docs),'distinct IDs',len(set(k for k,r in docs)),
      'numbered lines',Counter(x.side for k,r in docs for x in r))
# All contiguous windows, never jump unknown lines, columns, notices or surfaces.
# Also test genuine numbered group endings, separated from incidental windows.
hits=defaultdict(list)
ends=defaultdict(list)
quartets=defaultdict(list)
groups=Counter()
def scan(k,g,index,suffix):
    for n in range(2,min(4,len(g))+1):
        for i in ([len(g)-n] if suffix else range(len(g)-n+1)):
            w=g[i:i+n]
            signs=tuple(x.sign for x in w)
            if not suffix and signs==Q:quartets[k].append(w)
            if not all(re.fullmatch(r'M\d+\S*',s) for s in signs):continue
            if not all(re.fullmatch(r'\d+\(N[\w@]+\)( \d+\(N[\w@]+\))*',clean(x.amount)) for x in w):continue
            key=tuple((x.sign,clean(x.amount)) for x in w)
            index[k,w[0].side,key].append((w[0].segment,w[0].num,w[-1].num,not any('[' in x.label+x.amount or ']' in x.label+x.amount for x in w)))
for k,r in docs:
    for _,seg in groupby(r,lambda x:x.segment):
        g=list(seg)
        scan(k,g,hits,False)
        for _,sub in groupby(g,lambda x:re.match(r'\d+',x.num)[0]):
            h=list(sub)
            if len(h)>1 and any(re.match(r'\d+\.?[a-zA-Z]',x.num) for x in h):
                groups[k,h[0].side]+=1
                scan(k,h,ends,True)
print('lettered groups',groups)
for title,index in [('lettered suffix',ends),('any window',hits)]:
    for n in (2,3,4):
        z=[(len(v),k,s,key,v) for (k,s,key),v in index.items() if len(key)==n and len(v)>=2]
        print(title,n,'repeated types by tablet/surface',len(z),'tablets',len(set(t[1] for t in z)))
        for count,k,s,key,v in sorted(z,reverse=True):
            print(count,k,s,key,'unbracketed',sum(x[-1] for x in v),'locations',[(a,b,c) for a,b,c,d in v])
print('all Q windows by surface',Counter((k,w[0].side) for k,v in quartets.items() for w in v))
for k,r in docs:
    if k not in quartets:continue
    print('\nFULL ATF',next(b for b in blocks if b.split()[0]==k))
    rows=[w for w in quartets[k] if w[0].side=='obverse']
    print('Q',Q,'prediction',P)
    states=Counter()
    for w in rows:
        v=tuple(x.unit for x in w)
        state='conflict' if any(a!=b and a!=None for a,b in zip(v,P)) else 'partial' if None in v else 'match'
        states[state]+=1
        print(' '.join(x.num+x.label+':'+x.amount for x in w),state)
    print(states)
    if not rows:continue
    for mode in ('as edited','no brackets','no marks'):
        stats=Counter()
        for w in rows:
            for x,p in zip(w,P):
                if x.unit is None: stats['unknown or other code']+=1
                elif mode!='as edited' and re.search(r'[\[\]]' if mode=='no brackets' else r'[\[\]#?!]',x.label+x.amount):stats['excluded']+=1
                else:stats['agree' if x.unit==p else 'conflict']+=1
        print(mode,stats)
    rev=[x for x in r if x.side=='reverse']
    for j,(s,p) in enumerate(zip(Q,P)):
        col=[w[j] for w in rows]
        known=[x.unit for x in col if x.unit is not None]
        gaps=sum(clean(x.amount)=='...' for x in col)
        print(s,'predicted',p*len(rows),'N01 known count,sum',len(known),sum(known),
              'ellipsis',gaps,'other',len(col)-len(known)-gaps,'sum filling only ellipses',sum(known)+p*gaps,
              'reverse',[(x.label,x.amount) for x in rev if x.sign==s])
    if k!=target:continue
    assert len(rows)==14 and [w[0].num for w in rows]==[str(i)+'.d.' for i in range(1,15)]
    assert [x.sign for x in rev[-4:]]==list(Q)
    # release115 tables restricted to codes present in quartet; scaled to N01.
    for table,base in [('S/D/B',10),('C',6)]:
        t={'N01':1,'N14':base}
        def val(q):
            if clean(q)=='...':return None
            total=0
            for a in clean(q).split():
                m=re.fullmatch(r'(\d+)\((N\d+)\)',a)
                total+=int(m[1])*t[m[2]]
            return total
        for note in (False,True):
            R=[val(x.amount) for x in rev[-4:]]
            if note:
                assert '# 6(N01) on tablet' in raw.decode() and rev[-2].amount=='[2(N14)] 8(N01)'
                R[2]=val(rev[-2].amount.replace('8(N01)','6(N01)'))
            print(table,t,'6-note' if note else 'edited','sign fixed filled reverse reverse-fixed reverse-filled')
            for j,(s,p,y) in enumerate(zip(Q,P,R)):
                fixed=len(rows)*p
                filled=sum(p if w[j].unit is None else w[j].unit for w in rows)
                print(s,fixed,filled,y,None if y is None else y-fixed,None if y is None else y-filled)
    # All possible 1/2 swaps in the last middle pair, others as edited and gaps templated
    print('last e,f -> e,f sums',[(e,f,13+e,26+f) for e,f in product((1,2),repeat=2)])

print('All obverse 1121 windows with exact N01 codes, grouped by tablet and sign order')
for (k,s,key),v in hits.items():
    if s!='obverse' or tuple(a for _,a in key)!=tuple(str(p)+'(N01)' for p in P):continue
    signs=tuple(x for x,_ in key)
    doc=dict(docs)[k]
    print(k,signs,len(v),'unbracketed',sum(a[-1] for a in v))
    if signs==Q:continue
    print(next(b for b in blocks if b.split()[0]==k))
    for sign,p in zip(signs,P):
        print(sign,'prediction for matching windows',len(v)*p,'reverse',[(x.num,x.label,x.amount) for x in doc if x.side=='reverse' and x.sign==sign])
