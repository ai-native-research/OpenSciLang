"""python -B bounds.py ../starter_data/proto_elamite.atf"""
from pathlib import Path
import sys, re
from collections import Counter
from fractions import Fraction
import contextlib, io
import partial as p
with contextlib.redirect_stdout(io.StringIO()):
    import extend
ext=vars(extend)
base=[(k,n,f,ext['base'][k][1],[]) for k,n,f in p.records(p.raw) if k in ext['base']]

print('SHA256',p.EXPECTED,'split',len(ext['seen']),'D in 120ths',p.D)
print('N01 units. Retained indices start at 1. Omitted indices start separately on each face.')
def amount(x):
    return str(Fraction(x,120))

def audit_missing(k,n,f,audit,groups):
    missing={'@obverse':[], '@reverse':[]}
    for side,c,line in audit:
        if c=='OMIT':
            a,comma,q=line.partition(' ')[2].partition(',')
            assert comma and q.strip()=='[...]'
            missing[side].append(a.strip())
    o,r=missing.values()
    if not o and not r:
        return
    print(' OMIT O',o,'R',r)
    full=ext['groups_for'](n+len(o),f[:n]+[(a,'') for a in o]+f[n:]+[(a,'') for a in r])
    for i,a in enumerate(o):
        x=p.terminal(a,False)
        js=[j for j,(label,q) in enumerate(f[n:]) if x!='-' and x in p.tokens(label)]
        if len(js)==1:
            stats['missing O unique retained R']+=1
            if len(groups[js[0]])>=2:
                stats['missing O to merged']+=1
    for j,g in enumerate(groups):
        lost=sorted(set(g)-set(full[j]))
        added=[i-n for i in full[j] if i>=n]
        if lost:
            stats['destinations losing links']+=1
            stats['lost O links']+=len(lost)
            stats['conflicting missing R rows']+=len({b for i in lost for b,a in enumerate(r)
                                                     if p.terminal(f[i][0],False) in p.tokens(a)})
        if added:
            stats['missing O unique after restoring R']+=len(added)
        if lost or added:
            typ='merged' if len(g)>=2 else 'single' if g else 'empty'
            print(' LINK',k,'R',j+1,typ,'lost O',p.ids(lost),'added missing O',p.ids(added))
            for i in lost:
                x=p.terminal(f[i][0],False)
                print('   O',i+1,x,'also in missing R',p.ids([b for b,a in enumerate(r) if x in p.tokens(a)]))
    for b,g in enumerate(full[len(groups):]):
        if g:
            print(' NEW destination',k,'missing R',b+1,'O',p.ids(i for i in g if i<n),'missing O',p.ids(i-n for i in g if i>=n))
    for b,a in enumerate(o):
        x=p.terminal(a,False)
        if x!='-':
            print(' missing O',b+1,x,'retained R',p.ids(j for j,(label,q) in enumerate(f[n:]) if x in p.tokens(label)),
                  'missing R',p.ids(j for j,label in enumerate(r) if x in p.tokens(label)))
    return full

for name,rows,expected in [('base',base,(21,10)),('ellipsis',ext['samples']['ellipsis'],(40,18))]:
    stats=Counter()
    counts=Counter()
    conflicts=Counter()
    cases=merged=failed=0
    for k,n,f,v,audit in sorted(rows):
        if len(f)-n<2 or any(sum(w[:n])==sum(w[n:]) for w in v.values()):
            continue
        cases+=1
        groups=ext['groups_for'](n,f)
        active=[j for j,g in enumerate(groups) if len(g)>=2]
        print('\n',name,k,'O',n,'R',len(groups),'tables',*v)
        full=audit_missing(k,n,f,audit,groups)
        if not active:
            continue
        merged+=1
        diff={t:{j:sum(w[i] for i in groups[j])-w[n+j] for j in active} for t,w in v.items()}
        over={j for j in active if all(d[j]>0 for d in diff.values())}
        hits={j for j in active if any(d[j]==0 for d in diff.values())}
        # Require a single witness for all equalities and every avoidable excess.
        witnesses=[t for t,d in diff.items() if {j for j in active if d[j]>0}==over
                   and {j for j in active if d[j]==0}==hits]
        assert witnesses and len(hits)==p.evaluate(groups,v,n)[1]
        failed+=bool(over)
        print(' shared witnesses',*witnesses)
        for j in active:
            g=groups[j]
            cat='over' if j in over else 'equal' if j in hits else 'short'
            counts[cat]+=1
            signs={('>' if d[j]>0 else '=' if d[j]==0 else '<') for d in diff.values()}
            stats['signs '+''.join(sorted(signs))]+=1
            if full and full[j]!=g:
                conflicts[cat]+=1
            print(' PRED',k,'R'+str(j+1),cat,'O',p.ids(g),'ends',sorted({p.terminal(f[i][0],False) for i in g}),
                  'label',f[n+j][0])
            for t,w in v.items():
                a=w[n+j]
                print('  ',t,'sum',amount(a+diff[t][j]),'target',amount(a),'delta',amount(diff[t][j]),
                      'terms','+'.join(amount(w[i]) for i in g))
    assert (cases,sum(counts.values()))==expected
    print('SUMMARY',name,cases,'merged tablets',merged,'with unavoidable excess',failed,
          'predictions',dict(counts),'changed membership',dict(conflicts),'unchanged',dict(counts-conflicts))
    print('AUDIT',name,dict(stats))
