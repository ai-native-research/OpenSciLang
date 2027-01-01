"""python continuation116.py proto_elamite.atf
Fixed exclusion list from release115 extend.base and samples['ellipsis']
with >=2 retained reverse fields (26 + 42). Strict parser and exclusions from broad116.py. Examples decode separately.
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


from itertools import product
assert hashlib.sha256(raw).hexdigest()=='43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'
focus={'P008294','P008310'}
def classify(k,r,motifs,verbose=False):
    lines=data[k].splitlines()
    hits=[]
    for pair,(i,j) in edges(r):
        for d,p in enumerate((pair,pair[::-1])):
            if p not in motifs: continue
            a,b=[lines[t-1].strip().split()[0] for t in (i,j)]
            g='shared' if re.match(r'\d+',a)[0]==re.match(r'\d+',b)[0] else 'across'
            hits.append((p,d,g,a,b,i,j))
    # Count distinct physical adjacencies per oriented O motif in either R order.
    freq=defaultdict(set)
    for p,d,g,a,b,i,j in hits: freq[p].add((i,j))
    result=defaultdict(Counter)
    for p,d,g,a,b,i,j in hits:
        h='once' if len(freq[p])==1 else 'repeat'
        if verbose: print(k,'FB'[d],*p,h,g,i,j,a,b,lines[i-1].strip(),'/',lines[j-1].strip())
        for key in ('total',h,g,h+'_'+g,'types_'+h):
            if key.startswith('types'): result[key][d,p]=1
            else: result[key][d,p]+=1
    return {key:tuple(sum(v for (di,p),v in c.items() if d==di) for d in (0,1)) for key,c in result.items()}

def tail(values):
    f,b=map(sum,zip(*values.values())) if values else (0,0)
    net={k:a-z for k,(a,z) in values.items() if a!=z}
    hist=Counter({0:1})
    for w in net.values():
        new=Counter()
        for x,n in hist.items():
            new[x+w]+=n
            new[x-w]+=n
        hist=new
    assert sum(hist.values())==2**len(net) and hist[f-b]
    return f,b,f-b,len(values),len(net),Fraction(sum(n for x,n in hist.items() if x>=f-b),2**len(net)),net

keys='total repeat once shared across repeat_shared repeat_across once_shared once_across types_repeat types_once'.split()
def scan(clean):
    print('strict exclude bracket words',clean)
    results={}
    for k in sorted(data):
        o,r=parse(data[k],'strict',clean)
        motifs={p for p,n in Counter(p for p,_ in edges(o)).items() if n>=2}
        if not motifs: continue
        a=classify(k,r,motifs,not clean)
        assert classify(k,r[::-1],motifs)=={key:v[::-1] for key,v in a.items()}
        results[k]=a
    for name,ids in [('new',results.keys()-prior),('full',results.keys()),('prior',prior),
                     ('new-drop2',results.keys()-prior-focus),('full-drop2',results.keys()-focus),
                     ('294',{'P008294'}),('310',{'P008310'})]:
        print(name,'with O motif',len(ids & results.keys()),'F B net matched informative upper nets')
        for key in keys:
            print(key,*tail({k:results[k][key] for k in sorted(ids & results.keys()) if key in results[k]}))
scan(False)
scan(True)

def examples(k):
    section='O'
    groups=defaultdict(list)
    for l in data[k].splitlines():
        l=l.strip()
        if l=='@reverse': section='R1'
        if l=='@column 2': section='R2'
        if not re.match(r'^\d',l): continue
        label,_,q=l.partition(',')
        if not q.strip(): continue
        num,*words=label.split()
        sign=re.sub(r'[#!?\[\]]','',words[-1])
        c=Counter()
        for t in q.split():
            m=re.fullmatch(r'(\d+)\((N01|N02|N14)\)[#?!]*',t)
            if not m:
                c=None
                break
            c[m[2]]+=int(m[1])
        groups[section].append((num,sign,c))
    for s,rows in groups.items():
        print(k,s,len(rows),'quantified rows',Counter(tuple(sorted(c.items())) if c else '?' for n,x,c in rows))
        print([(n,x) for n,x,c in rows])
    o,r=groups['O'],groups['R1']
    def amount(c,w=10):
        return c['N01']+w*c['N14']
    if k=='P008294':
        for w in (10,6):
            for x in sorted({x for n,x,c in r if re.fullmatch(r'M\d+\S*',x)}):
                def vals(rows):
                    return [(n,amount(c,w) if c else None) for n,y,c in rows if x==y]
                left,right=vals(o),vals(r)
                print('N14=',w,x,left,'known sum',sum(v or 0 for n,v in left),'R',right)
        return
    t=groups['R2']
    assert all(c==Counter(N01=1) for n,x,c in r)
    oo,rr=parse(data[k],'strict',False)
    motifs={p for p,n in Counter(p for p,_ in edges(oo)).items() if n>=2}
    split=next(i for i,l in enumerate(data[k].splitlines(),1) if l.strip()=='@column 2')
    for col in (1,2):
        print('R',col,classify(k,[(i,a) for i,a in rr if 1+(i>=split)==col],motifs))
    for w in (10,6):
        target={x:amount(c,w) for n,x,c in t}
        for title,rows in [('O',o),('O+R1',o+r)]:
            base=Counter()
            extra=Counter()
            for n,x,c in rows:
                base[x]+=amount(c,w)
                extra[x]+=c['N02']
            # Every coefficient assigned once. Grand balance forces N02 weight.
            weight=Fraction(sum(target.values())-sum(base.values()),sum(extra.values()))
            source={x:v+weight*extra[x] for x,v in base.items()}
            print('N14',w,title,'N01',base,'N02',+extra,'forced N02/unit',weight,'target',target)
            solutions=[]
            if weight>0:
                for dest in product(target,repeat=len(source)):
                    calc=Counter()
                    for y,v in zip(dest,source.values()): calc[y]+=v
                    if calc==target: solutions.append(dict(zip(source,dest)))
            print('whole terminal classes unrestricted solutions',len(solutions),solutions)
            print('preserve shared labels',[a for a in solutions if all(a[x]==x for x in target.keys() & source.keys())])
for k in sorted(focus): examples(k)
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


# Release115 partial.py tables/value above. Test only involved fields,
# requiring one common table per hit, with no completion of missing amounts.
def paired(k):
    o,r=parse(data[k],'strict',False)
    loc=defaultdict(list)
    for p,ij in edges(o): loc[p].append(ij)
    lines=data[k].splitlines()
    def q(i):
        body=lines[i-1].strip().partition(' ')[2]
        if ',' in body: return body.partition(',')[2]
        return body[re.search(r'(?<!\S)\[?(?:\d+|n)\([Nn]',body).start():]
    def evaluate(rows):
        out=defaultdict(Counter)
        for edge,ij in edges(rows):
            for d,p in enumerate((edge,edge[::-1])):
                if len(loc[p])<2: continue
                target=ij[::-1] if d else ij
                for scope,groups in [('paired',list(zip(*loc[p]))),('all',[[i for i,a in o if x in a] for x in p])]:
                    status='unknown'
                    for t in tables:
                        vals=[[value(q(i),t) for i in g] for g in groups]
                        goal=[value(q(i),t) for i in target]
                        if not all(goal+vals[0]+vals[1]): continue
                        status='miss'
                        if list(map(sum,vals))==goal:
                            status='hit'
                            if rows is r: print('joint hit',scope,k,p,d,ij,vals,goal)
                            break
                    out[scope,status][d]+=1
        return {key:(c[0],c[1]) for key,c in out.items()}
    a=evaluate(r)
    assert evaluate(r[::-1])=={key:v[::-1] for key,v in a.items()}
    return a
joint={k:paired(k) for k in sorted(data)}
for name,ids in [('new',data.keys()-prior),('full',data.keys()),('focus',focus)]:
    for key in product(('paired','all'),('hit','miss','unknown')):
        print(name,key,*tail({k:joint[k][key] for k in sorted(ids) if key in joint[k]}))

# Descriptive sensitivity: keep P008310 R2 and remove P008294 R and P008310 R1.
for cohort in ['new','full']:
    kept={}
    for k in sorted(data):
        if (cohort=='new' and k in prior) or k=='P008294': continue
        o,r=parse(data[k],'strict',False)
        if k=='P008310':
            boundary=next(i for i,l in enumerate(data[k].splitlines(),1) if l.strip()=='@column 2')
            r=[row for row in r if row[0]>=boundary]
        motifs={p for p,n in Counter(p for p,_ in edges(o)).items() if n>=2}
        if not motifs: continue
        a=classify(k,r,motifs)
        assert classify(k,r[::-1],motifs)=={key:v[::-1] for key,v in a.items()}
        if a: kept[k]=a['total']
    print(cohort,'omit continuations',*tail(kept))
