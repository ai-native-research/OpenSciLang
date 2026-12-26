"""Check combinatorics with water.bonds and inspect selected reversals.
dainuofei. CC BY 4.0.
"""
from collections import Counter
import numpy as np
from diagnostics import finite
import water
from sources import raw_path, rows, require


def directed_moves(mols, limit):
    bound, *total = map(int,limit.split('+'))
    links = water.bonds(mols)
    receive = Counter(j for i, j in links)
    give = Counter(i for i, j in links)
    candidates = [set() for _ in mols]
    for i,j in links:
        candidates[i].add(j)
    require(len(set(links))==len(links) and max(give.values())<=2, 'ambiguous graph')
    result = set()
    # Enumerate paths by breadth rather than the depth first C++ traversal.
    level = [(i,) for i in range(len(mols))]
    for length in range(1, bound+1):
        following = []
        for group in level:
            root = group[0]
            for dest in candidates[group[-1]]:
                if dest==root and length>=3 and root==min(group):
                    result.add('C-'+'-'.join(map(str,group)))
                elif dest not in group:
                    seq = (*group, dest)
                    if (give[root], receive[root], give[dest], receive[dest])==(2,1,1,2):
                        result.add('P-'+'-'.join(map(str,seq)))
                    if length<bound:
                        following.append(seq)
        level = following
    if not total:
        return result
    # Add cycles in sorted order to previously built, disjoint subsets.
    # For both studied graphs the shortest directed cycle has length four.
    cycles = sorted(tuple(map(int,r.split('-')[1:])) for r in result if r.startswith('C-'))
    packs = [(frozenset(),())]
    answers = set()
    for c in cycles:
        part = 'C-'+'-'.join(map(str,c))
        more = []
        for occupied, codes in packs:
            size = len(occupied)+len(c)
            if size>total[0] or not occupied.isdisjoint(c):
                continue
            seq = (*codes,part)
            if len(seq)>1:
                answers.add('+'.join(seq))
            if size+3<=total[0]:
                more.append((occupied.union(c),seq))
        packs.extend(more)
    return answers


def reversals(a,b,move):
    directed = set()
    for step in move.split('+'):
        kind, *path = step.split('-')
        points = list(map(int,path))
        if kind=='C':
            points.append(points[0])
        directed.update(zip(points,points[1:]))
    before, after = set(water.bonds(a)), set(water.bonds(b))
    if not directed <= before:
        return False
    expected = (before-directed) | {(j,i) for i,j in directed}
    return expected==after


def components(mols,kinds):
    """List all ice components by size, then by smallest molecule index."""
    active = {i for i,k in enumerate(kinds) if k}
    adj = {i:set() for i in active}
    for i,near in enumerate(water.neighbours(mols)):
        for j in near:
            if i in active and j in active:
                adj[i].add(j)
                adj[j].add(i)
    groups = []
    while active:
        todo = {min(active)}
        found = set()
        while todo:
            i = todo.pop()
            active.remove(i)
            found.add(i)
            todo |= adj[i] & active
        groups.append(sorted(found))
    return sorted(groups,key=lambda row:(-len(row),row[0]))


def compare_core(a,b):
    # Compare O frames after removing a single common proper rigid motion.
    def centered(m):
        p = np.asarray(m)[:,0]
        return p-p.mean(axis=0)
    pa, pb = centered(a), centered(b)
    finite(pa,pb)
    u, _, vt = np.linalg.svd(pb.T@pa)
    finite(u,_,vt)
    rotation = u@np.diag([1.,1.,np.sign(np.linalg.det(u@vt))])@vt
    d = np.linalg.norm(pb@rotation-pa,axis=1)
    finite(rotation,d)
    ca, cb = (set(water.ice(m)[1]) for m in (a,b))
    def near(m):
        return list(map(set,water.neighbours(m)))
    na, nb = near(a),near(b)
    print(' oxygen RMSD, max, which, neighbour sets changed',
          f'{np.sqrt(np.mean(d*d)):.7f}', f'{max(d):.7f}', int(np.argmax(d)),
          sum(x!=y for x,y in zip(na,nb)))
    print(' core',len(ca),len(cb),'lost',sorted(ca-cb),'gained',sorted(cb-ca))
    ka, kb = water.ice(a)[0],water.ice(b)[0]
    print('  groups',list(map(len,components(a,ka))),'to',list(map(len,components(b,kb))))
    print('  changed ice types',[(i,x or '-',y or '-') for i,(x,y) in enumerate(zip(ka,kb)) if x!=y])
    def corr(m,n,i,j):
        def rays(k):
            return [water.unit(water.sub(m[t][0],m[k][0])) for t in sorted(n[k])]
        c = water.correlation(rays(i),rays(j))
        return ('S' if c<=-.8 else 'E' if -.35<=c<=.25 else 'other')+f'({c:.7f})'
    for i in sorted(ca ^ cb):
        print(' ', i, ka[i] or '-', kb[i] or '-')
        for j in sorted(na[i] | nb[i]):
            print('   ',j,corr(a,na,i,j) if j in na[i] else '-',
                  corr(b,nb,i,j) if j in nb[i] else '-')


def check_sweeps(records):
    items = {(r['model'],r['name']):r for r in records}
    for run in rows('runs.csv'):
        if run['method']!='sweep':
            continue
        model, src, tag = run['model'],run['start'],run['id']
        base = items[model,src]
        trials = rows(f'data/{tag}.csv')
        codes = directed_moves(base['mols'],run['steps_or_bound'])
        labels = {r['move']:r for r in trials}
        require(len(trials)==len(codes) and set(labels)==codes, tag+' move set')
        require(all(int(r['core'])>=0 for r in trials), tag+' unconverged trial')
        require(all((int(r['core'])>=10)!=(base['core']>=10) if r['changed']=='1'
                    else (int(r['core'])>=10)==(base['core']>=10) for r in trials), tag+' classes')
        print(tag,'total',len(trials),'number of cycles per move',dict(Counter(k.count('C-') for k in codes)),
              'lower',sum(int(r['lower']) for r in trials),
              'changed',sum(int(r['changed']) for r in trials),
              'changed and exact graph',sum(r['changed']==r['graph_match']=='1' for r in trials))
        for name in run['products'].split():
            path = raw_path(name)
            code, = [s[5:] for s in path.read_text().splitlines()[1].split() if s.startswith('move=')]
            r=items[model,name]
            trial = labels[code]
            same = reversals(base['mols'],r['mols'],code)
            require(r['core']==int(trial['core']) and same==bool(int(trial['graph_match'])), name)
            require((r['e'] < base['e']-1e-5)==bool(int(trial['lower'])), name+' order')
            print(name,code,'matches reversed graph',same,'delta',f"{r['e']-base['e']:.7f}")
            compare_core(base['mols'],r['mols'])


def stored_move(name):
    line = (raw_path(name)).read_text(encoding='utf8').splitlines()[1]
    move, = [k[5:] for k in line.split() if k.startswith('move=')]
    return move


def reversals_to_check():
    a,b = stored_move('D2i-i'),stored_move('D2i-u')
    both, = [name for r in rows('runs.csv') if r['id']=='D3i'
             for name in r['products'].split() if stored_move(name)==a+'+'+b]
    yield 'rings','H10i','D2i-i','D2i-u',both,a,b
    # H13u is an independent realization of one corner, not a D4u product.
    # Rebuild this trial to check it really returns to H13u in TIP4P.
    yield ('path_ring','H17u','D4u-u','H13u','D5u-u',
           stored_move('D4u-u'),stored_move('D5u-u'))


def joint_table(records):
    """Inspect the graph and energetic interaction of two disjoint reversals."""
    items = {(r['model'],r['name']):r for r in records}
    table = []
    for case,start,left,right,joint,a,b in reversals_to_check():
        require(set(a.split('-')[1:]).isdisjoint(b.split('-')[1:]), case)
        for key in dict.fromkeys(r['model'] for r in records):
            base = items[key,start]
            values = []
            for name,move in [(start,''),(left,a),(right,b),(joint,a+'+'+b)]:
                r = items[key,name]
                match = not move or reversals(base['mols'],r['mols'],move)
                values.append(r['e']-base['e'])
                table.append([case,key,r['row'],name,r['core'],int(match),
                              f'{values[-1]:.7f}',''])
            table[-1][-1]=f'{values[3]-values[2]-values[1]:.7f}'
    return table


def rebuild(mols, move):
    """Independently realize a recorded path or cycle using water.py geometry."""
    links = set(water.bonds(mols))
    trial = list(mols)
    def ray(u,v):
        return np.asarray(water.unit(water.sub(v,u)))
    for code in move.split('+'):
        mode, *ids = code.split('-')
        path = list(map(int,ids))
        loop = mode=='C'
        for k,i in enumerate(path):
            oxygen = mols[i][0]
            j = path[(k+1)%len(path)] if k+1<len(path) or loop else None
            def donates(h,d):
                return ray(h,oxygen) @ ray(h,mols[d][0]) < -np.cos(np.pi/6)
            # Keep the H not directed towards the next oxygen. At a path end
            # keep the bonded H, freeing the dangling one.
            kept = [ray(oxygen,h) for h in mols[i][1:]
                    if (not donates(h,j) if j is not None else
                        any(i==s and donates(h,d) for s,d in links))]
            require(len(kept)==1,(i,code,'hydrogen index'))
            if k or loop:
                target = ray(oxygen,mols[path[k-1]][0])
            else:
                friends = sorted({z for u,v in links for z in (u,v)
                                  if i in (u,v) and z!=i})
                require(len(friends)==3,code)
                target = -sum(ray(oxygen,mols[z][0]) for z in friends)
            trial[i] = water.rigid([oxygen,oxygen+target,oxygen+kept[0]])[0]
    return trial


def test_moves(records, compare, scratch):
    items = {r['name']:r for r in records if r['model']=='T'}
    for case,start,left,right,joint,a,b in reversals_to_check():
        for src,code,dest in ((start,a,left),(start,b,right),(start,a+'+'+b,joint),
                              (left,b,joint),(right,a,joint)):
            before,after = items[src],items[dest]
            require(reversals(before['mols'],after['mols'],code),(case,src,dest))
            water.write(scratch,rebuild(before['mols'],code),'model=tip4p')
            compare('tip4p',scratch,after,case+' '+src+' -> '+dest)
