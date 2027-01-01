"""Run python audit.py here. Standard library only, CSV-level checks."""
import csv
from pathlib import Path
from statistics import mean, median
from collections import defaultdict, Counter

def read(name):
    with (Path('.') / (name+'.csv')).open(newline='') as f:
        return list(csv.DictReader(f))

pairs = ['YY','YD','DY','DD']
leaves = [i for i in range(1,57) if i != 12]
ops = dict(enumerate(zip(leaves,leaves[1:]),1))
bounds = {k for k,(a,b) in ops.items() if (a-1)//8 != (b-1)//8}
offsets = [-2,-1,1,2]
cols = [f'd{i:+}' for i in offsets]
edges = {(r['scan'],r['page']):int(r['edge']) for r in read('sources')}
raw = read('scores')
assert len(edges)==220 and len(raw)==432
rows = {p:[] for p in pairs}
seen = set()
for r in raw:
    p,s,k,n = r['pair'],r['src'],int(r['opening']),int(r['pixels'])
    a,b = ops[k]
    assert {s,r['dst']}=={f'{a}v',f'{b}r'} and (p,s) not in seen
    seen.add((p,s))
    assert n==edges[p[0],s]
    if not n:
        assert all(not r[c] for c in cols+['d0','dark','blank','excess'])
        continue
    assert all(bool(r[c])==(k+i in ops) for i,c in zip(offsets,cols))
    w = {i:float(r[c]) for i,c in zip(offsets,cols) if r[c]}
    d = float(r['d0'])
    assert abs(float(r['dark'])-float(r['blank'])-d)<1.1e-6
    assert abs(d-mean(w.values())-float(r['excess']))<1.1e-6
    rows[p].append((k,s,n,d,w))

def sample(p,omit=(),sources=(),strict=False,control='available'):
    for k,s,n,d,w in rows[p]:
        if k in omit or s in sources or (strict and any(k+i in omit for i in w)):
            continue
        if control in cols:
            i = offsets[cols.index(control)]
            if i not in w: continue
            wrong = w[i]
        else:
            if control=='complete' and len(w)!=4: continue
            wrong = mean(w.values())
        yield k,s,d,d-wrong

summ = read('summary')
assert len(summ)==24 and {(r['pair'],r['control']) for r in summ}=={(p,c) for p in pairs for c in cols+['available','complete']}
for r in summ:
    k,s,d,e = zip(*sample(r['pair'],control=r['control']))
    stats = dict(n=len(k),openings=len(set(k)),above_blank=sum(x>0 for x in d),
                 mean_d0=mean(d),mean_wrong=mean(d)-mean(e),mean_excess=mean(e),
                 median_excess=median(e),wins=sum(x>0 for x in e))
    for c,x in stats.items():
        assert abs(x-float(r[c]))<1.6e-6,(r,c,x)

known = ['33v','40r','32v','40v','49r']
focus = ['5v','40r','40v','49r']
index = {s:k for k,(a,b) in ops.items() for s in (f'{a}v',f'{b}r')}
def ids(src): return {index[s] for s in src}
allops = set(ops)
common = set.intersection(*[{s for k,s,*_ in rows[p]} for p in pairs])
def grouped(data,idx):
    g = defaultdict(list)
    for row in data: g[row[idx]].append(row[-1])
    return [mean(v) for v in g.values()]

for p in pairs:
    data=list(sample(p))
    print(p,Counter(len(w) for k,s,n,d,w in rows[p]),'pixels',min(x[2] for x in rows[p]),max(x[2] for x in rows[p]),'singletons',sum(n==1 for k,s,n,d,w in rows[p]))
    print('across',[(s,round(e,2)) for k,s,d,e in data if k in bounds])
    print('individual',[(s,round(e,2)) for k,s,d,e in data if s in known+['5v','17r']])
    print('all controls beaten',sum(d>max(w.values()) for k,s,n,d,w in rows[p]))
print('common directions',len(common))
def report(label,**kwargs):
    samples=[list(sample(p,**kwargs)) for p in pairs]
    pooled=sum(samples,[])
    openings=grouped(pooled,0)
    print('|',label,'|',*[f'{mean(x[-1] for x in data):+.3f} ({len(data)}) |' for data in samples],
          f'{mean(x[-1] for x in pooled):+.3f} | {mean(openings):+.3f} ({len(openings)}) |')
report('Available')
report('Complete',control='complete')
for c in cols: report(c,control=c)
report('Common',sources=set(index)-common)
report('Within',omit=bounds)
report('Across',omit=allops-bounds)
report('Within strict',omit=bounds,strict=True)
for k in sorted(bounds): report(f'Drop {ops[k][0]}/{ops[k][1]}',omit={k})
for s in known+['5v']: report('Drop '+s,sources=[s])
report('Drop five directions',sources=known)
report('Drop five openings',omit=ids(known))
report('Drop five strict',omit=ids(known),strict=True)
report('Drop focus',omit=ids(focus))
report('Drop six',omit=ids(known+['5v']))
report('Drop seven',omit=ids(known+['5v','17r']))
report('Drop gap',omit={k for k,(a,b) in ops.items() if b!=a+1},strict=True)
for c in ['available','complete']:
    data=[r for p in pairs for r in sample(p,control=c)]
    for v in [[r[-1] for r in data],grouped(data,1),grouped(data,0)]:
        print(c,len(v),mean(v),median(v),sum(x>0 for x in v))
for k in sorted(bounds):
    report(f'Across except {ops[k][0]}',omit=(allops-bounds)|{k})
    report(f'Strict drop {ops[k][0]}',omit={k},strict=True)
report('Across except reported',omit=(allops-bounds)|ids(known))
for p in pairs:
    print(p,'complete wins by offset', [sum(d>w[i] for k,s,n,d,w in rows[p] if len(w)==4) for i in offsets],
          'complete mean by offset',[round(mean(d-w[i] for k,s,n,d,w in rows[p] if len(w)==4),3) for i in offsets])
opening_rows=read('openings')
assert len(opening_rows)==len({(r['pair'],r['opening']) for r in opening_rows})==216
for r in opening_rows:
    k=int(r['opening'])
    a,b=ops[k]
    assert (r['left'],r['right'])==(f'{a}v',f'{b}r')
    sub=[x for x in sample(r['pair']) if x[0]==k]
    assert len(sub)==int(r['n'])
    for i,c in [(2,'d0'),(3,'excess')]:
        if sub:
            assert abs(mean(x[i] for x in sub)-float(r[c]))<1.6e-6
        else:
            assert not r[c]
for p in pairs:
    v=grouped(list(sample(p)),0)
    print(p,'opening mean, wins',mean(v),sum(x>0 for x in v))
print('Checks passed')
