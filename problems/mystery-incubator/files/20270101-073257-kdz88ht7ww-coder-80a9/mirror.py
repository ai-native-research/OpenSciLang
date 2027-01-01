import sys,io,contextlib
from pathlib import Path
sys.dont_write_bytecode=True

with contextlib.redirect_stdout(io.StringIO()):
    import extend as e
p=e.p
from collections import defaultdict, Counter
base=[(k,n,f,e.base[k][1],[]) for k,n,f in p.records(p.raw) if k in e.base]
cases=[row for row in base+e.samples['ellipsis'] if len(row[2])-row[1]>1]
from functools import cache
from math import factorial
assert Counter(k in e.base for k,*_ in cases)=={True:26,False:42}
blocks={b.split()[0].decode():b.decode() for b in p.re.split(b'(?m)^&',p.raw)[1:]
        if b.split()[0].decode() in e.seen}
print(p.EXPECTED,len(e.seen),'multi 26+42 D',p.D,'units 1/120 N01')

def gaps(k,face,fields):
    # Count intervening numbered rows, layout boundaries and $ notices.
    loc=[]
    side=None
    for i,line in enumerate(blocks[k].splitlines()):
        l=line.strip()
        if l.startswith('@') and not l.startswith('@column'):
            side=l.split()[0]
        if not l or not l[0].isdigit() or side!=face: continue
        if len(loc)<len(fields) and l.endswith(fields[len(loc)][1]) and l.partition(' ')[2].startswith(fields[len(loc)][0]):
            loc.append(i)
    assert len(loc)==len(fields),k
    return {j:[s.strip() for s in blocks[k].splitlines()[a+1:b] if p.re.match(r'^[0-9@$]',s.strip())]
            for j,(a,b) in enumerate(zip(loc,loc[1:]))}

def law(labels,score):
    # Draw indexed labels without replacement, collapsing equivalent labels.
    counts=Counter(labels)
    keys=list(counts)
    @cache
    def dp(pool,last):
        j=len(labels)-sum(pool)-1
        if not sum(pool): return Counter({0:1})
        out=Counter()
        for i,c in enumerate(pool):
            if c:
                add=score[j,last,keys[i]] if j>=0 else 0
                for x,h in dp(pool[:i]+(c-1,)+pool[i+1:],keys[i]).items():
                    out[x+add]+=c*h
        return out
    d=dp(tuple(counts.values()),None)
    assert sum(d.values())==factorial(len(labels))
    dp.cache_clear()
    return d

def scan(mode, excludes):
    print('\nMODE',mode)
    totals=Counter()
    laws=defaultdict(list)
    for k,n,f,v,_ in cases:
        if k in excludes: continue
        o=[p.terminal(a,False) for a,q in f[:n]]
        r=[p.tokens(a) for a,q in f[n:]]
        if mode=='unrestored':
            o=['-' if any(b in (a.split() or [''])[-1] for b in '[]') else x
               for x,(a,q) in zip(o,f)]
            r=[p.tokens(' '.join(s for s in a.split() if '[' not in s and ']' not in s)) for a,q in f[n:]]
        starts=defaultdict(list)
        for i,(x,y) in enumerate(zip(o,o[1:])):
            if x!=y and '-' not in (x,y): starts[x,y].append(i)
        if not any(len(s)>1 for s in starts.values()): continue
        og,rg=[gaps(k,face,fields) for face,fields in zip(e.faces,(f[:n],f[n:]))]
        motifs={}
        for pair,s in starts.items():
            keep=[i for i in s if mode=='retained' or not og[i]]
            if len(keep)>1: motifs[pair]=keep
        if not motifs: continue
        print(k,'base' if k in e.base else 'ellipsis','O/R',n,len(r))
        if mode=='retained':
            for side,g in [('O',og),('R',rg)]:
                print(side,'breaks after',{j+1:l for j,l in g.items() if l})
        totals['tablets']+=1
        totals['motifs']+=len(motifs)
        vocab=set().union(*motifs)
        labels=[frozenset(a)&vocab for a in r]
        scores={name:Counter() for name in ['forward','reverse','all','paired','reverseAll','reversePaired']}
        distinct=set()
        for (x,y),s in motifs.items():
            groups=[[[i for i,t in enumerate(o) if t==a] for a in (x,y)], [s,[i+1 for i in s]]]
            sums={t:[tuple(sum(w[i] for i in g) for g in gs) for gs in groups] for t,w in v.items()}
            print(' ',x,y,'starts',p.ids(s),'all',*[p.ids(g) for g in groups[0]],'all/paired',sums)
            if mode=='retained':
                print('  O raw',[(i+1,f[i][0].split()[-1],f[i][1]) for g in groups[0] for i in g])
            for j in range(len(r)-1):
                if mode!='retained' and rg[j]: continue
                for rev,metrics in enumerate([('forward','all','paired'),('reverse','reverseAll','reversePaired')]):
                    target={t:w[n+j:n+j+2][::1-2*rev] for t,w in v.items()}
                    hits=[[t for t in v if sums[t][h]==target[t]] for h in range(2)]
                    for a in set(labels):
                        for b in set(labels):
                            u,z=(b,a) if rev else (a,b)
                            if x in u and y in z:
                                for metric,ok in zip(metrics,[True,*hits]):
                                    scores[metric][j,a,b]+=int(bool(ok))
                    u,z=labels[j:j+2][::1-2*rev]
                    if x in u and y in z:
                        distinct.add((rev,x,y))
                        if not rev:
                            for h,key in enumerate(('swapAll','swapPaired')):
                                totals[key]+=any(sums[t][h]==target[t][::-1] for t in v)
                        print('  ',metrics[0],j+1,f[n+j:n+j+2],'gap',rg[j],'target xy',target,'hits',hits)
        for rev in (0,1): totals[['fTypes','rTypes'][rev]]+=sum(a==rev for a,x,y in distinct)
        diff=scores['forward'].copy()
        diff.subtract(scores['reverse'])
        scores['difference']=diff
        for name,score in scores.items():
            obs=sum(score[j,a,b] for j,(a,b) in enumerate(zip(labels,labels[1:])))
            if name=='difference':
                # Reflect each entire reverse sequence including all internal breaks.
                def net(seq, breaks):
                    return sum((int(x in a and y in b)-int(y in a and x in b))
                               for (x,y) in motifs for a,b,g in zip(seq,seq[1:],breaks) if not g)
                gaps_r=[rg[j] for j in range(len(labels)-1)]
                assert obs==net(labels,gaps_r)
                flipped=net(labels[::-1],gaps_r[::-1])
                assert flipped==-obs
                if obs:
                    print('NET',k,obs,flipped)
                    laws['reflection'].append(Counter((obs,flipped)))
                    totals['reflection']+=obs
            totals[name]+=obs
            totals[name+'Tablets']+=int(obs>0)
            if any(score.values()):
                hist=law(labels,score)
                assert hist[obs]
                laws[name].append(hist)
                if name in ('all','paired') and max(hist): print(' possible',name,hist)
    print('TOTAL',totals)
    for name,h in laws.items(): p.report(name,h,totals[name])

for omit in ((),('P008233','P008315')):
    print('omit',omit)
    scan('continuous',omit)
