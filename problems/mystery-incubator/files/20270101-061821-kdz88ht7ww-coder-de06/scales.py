"""Exact common-scale enumeration for P009048. Python 3.9+."""
import argparse
from fractions import Fraction
from itertools import combinations, product
from collections import defaultdict
from pathlib import Path
import phase

J = (1, 2, 4)
DEFAULT = Path(__file__).resolve().parent.parent / 'starter_data' / 'proto_elamite.atf'


def solve(groups, roles, values, targets):
    # All @b rows are wholly marked on this hash-locked tablet.
    catalog = phase.fixed(groups, roles, values)
    marked = {i:v for i,v in values.items() if roles.get(i)=='B'}
    assert marked == {4:120, 8:410, 17:461, 21:2}
    roots = {j:defaultdict(list) for j in J}
    universal = {j:[] for j in J}
    unknown = []
    for bits,(total,mask) in catalog.items():
        b = sum(v for i,v in marked.items() if bits & (1<<i))
        a = total-b
        if bits & phase.UNKNOWN:
            unknown.append((bits,a,b))
            continue
        for j in J:
            # known sum minus reverse target = c + d*q
            c,d = (a,b-targets[j]) if j==2 else (a-targets[j],b)
            if d:
                q = Fraction(-c,d)
                if q>0:
                    roots[j][q].append(bits)
            elif not c:
                universal[j].append(bits)
    assert sum(bool(u) for u in universal.values()) <= 1
    solutions = defaultdict(set)
    stats = []
    for i,j in combinations(J,2):
        k, = set(J)-{i,j}
        qs = roots[i].keys() & roots[j].keys()
        if universal[i]:
            qs.update(roots[j])
        if universal[j]:
            qs.update(roots[i])
        pairs = set()
        count = 0
        for q in sorted(qs):
            def hits(t):
                return universal[t]+roots[t].get(q,[])
            p,h = q.numerator,q.denominator
            target = targets[k]*(p if k==2 else h)
            for u,v in product(hits(i), hits(j)):
                if u&v:
                    continue
                pairs.add(q)
                count += 1
                used = u|v
                def record(w,x):
                    rows = {i:u,j:v,k:w}
                    solutions[q].add((tuple(rows[t] for t in J),x))
                if k==4:  # enumerate each wholly known triple once
                    for w in hits(k):
                        if not used&w:
                            record(w,None)
                for w,a,b in unknown:
                    if not used&w:
                        residual = target-a*h-b*p
                        if residual>=0:
                            record(w,Fraction(residual,h))
        stats.append(((i,j),len(qs),len(pairs),count))
    return solutions,stats,universal,catalog


def run(path, verbose=False):
    values,targets,roles = phase.read(path)
    results = {}
    for name,groups in phase.partitions(roles):
        sol,stats,univ,cat = solve(groups,roles,values,targets)
        results[name] = sol
        print(name,len(cat),'identities',{j:list(map(phase.ids,u)) for j,u in univ.items() if u})
        print('pair, shared scales, disjoint scales, disjoint pairs',stats)
        print('scales',len(sol),'triples',sum(map(len,sol.values())),
              'x>=45',sum(any(x is None or x>=45 for _,x in s) for s in sol.values()))
        for q in sorted(sol):
            choices = sorted(sol[q])
            if not verbose:
                choices = [max(choices,key=lambda z: (z[1] is None,z[1]))]
            for rows,x in choices:
                print(name,'q',q,'x',x if x is not None else 'unused',
                      *[(cat[b][1],phase.ids(b)) for b in rows])
    return results


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('atf',type=Path,nargs='?',default=DEFAULT)
    parser.add_argument('--all',action='store_true',help='show every selection in r1,r2,r4 order')
    args = parser.parse_args()
    run(args.atf,args.all)
