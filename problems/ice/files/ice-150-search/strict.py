#!/usr/bin/env python3
"""Strict neighbours at 3.5 A. CC BY 4.0, dainuofei.
Use the interval primitives in dainuofei's ice-charge-window/cores.py.
Only four-coordinated oxygens are classified. All neighbours enter P3.
"""
from decimal import Decimal
from itertools import product
import sys
from bindings import bound
from sources import raw_path, OUT, POTS, require, rows
from certify import B, UNIT, integer, frames
from cores import R, direction, kernel, bond, refine, label, largest
from extra import panels, SAVED, write_csv
from diagnostics import core_at
from network import reversals


def neighbours(p,delta,cut=R,half=0):
    # Consider every pair. An oxygen can move by at most sqrt(3)*delta.
    h = 2*B(3).sqrt()*delta*UNIT
    lo = ((cut-half-h)**2).lower().floor().unique_fmpz()
    hi = ((cut+half+h)**2).upper().ceil().unique_fmpz()
    lo,hi = int(lo),int(hi)
    inside = [set() for _ in p]
    borderline = []
    for i,(x,y,z) in enumerate(p):
        for j,(a,b,c) in enumerate(p[:i]):
            d = (x-a)**2 + (y-b)**2 + (z-c)**2
            if d < lo:
                inside[i].add(j)
                inside[j].add(i)
            elif d <= hi:
                borderline.append((i,j))
    require(len(borderline)<=8,'too many open distance comparisons')
    for bits in product((0,1), repeat=len(borderline)):
        graph = [a.copy() for a in inside]
        for (i,j),flag in zip(borderline,bits):
            if flag:
                graph[i].add(j)
                graph[j].add(i)
        yield graph


def decide(p,near,delta):
    rays = [[direction(p[i],p[j],delta) for j in sorted(a)] for i,a in enumerate(near)]
    norms = [kernel(a,a) for a in rays]
    types = ['']*len(p)
    tags = {}
    for i,adj in enumerate(near):
        if len(adj)!=4:
            continue
        options = []
        for j in sorted(adj):
            edge = min(i,j),max(i,j)
            if edge not in tags:
                n = norms[i]*norms[j]
                require(n>B('1e-12'),'small norm')
                c = kernel(rays[i],rays[j])/n.sqrt()
                if len(bond(c))>1:
                    c = refine(p,near,rays,norms,i,j,delta)
                tags[edge] = bond(c)
            options.append(tags[edge])
        possible = {label(v) for v in product(*options)}
        require(len(possible)==1,('undetermined label',i,options))
        types[i] = possible.pop()
    return types,largest(near,types)


def verify_frame(atoms,delta,cut=R):
    p = [tuple(map(integer,a)) for a in atoms[::3]]
    raw = [list(map(float,r)) for r in atoms]
    m = [raw[i:i+3] for i in range(0,len(raw),3)]
    ref = core_at(m,cut/UNIT,True)
    count = 0
    for graph in neighbours(p,delta,cut):
        require(decide(p,graph,delta)==ref, 'strict label or component')
        count += 1
    return m,*ref,count


def check():
    index = {}
    states = {}
    for tag in 'ms':
        for k,(code,block,v,r) in enumerate(bound(tag),1):
            (_,atoms), = frames(block)
            require(B(r['shift_upper'])<B('1e-6'),code)
            m,kind,core,ng = verify_frame(atoms,B('1e-6'))
            require(len(core)==int(v['all4']),code)
            index[code] = [code,v['model'],v['source'],ng,len(core),
                           ' '.join(f'{i}:{x}' for i,x in enumerate(kind) if x),
                           ' '.join(map(str,core))]
            if tag=='m' and v['source'] in ('D4i-i','D5i-i','D6i-i'):
                states[v['model'],v['source']] = m,kind,core
            if k%50==0:
                print('verified',code,file=sys.stderr,flush=True)
    return index,states


def pooled_intervals():
    # The per-frame intervals concern the same minima for every assignment.
    errors = {ref:Decimal(r['table_error_upper'])
              for tag in 'ms' for ref,_,_,r in bound(tag)}
    require(len(errors)==312 and all(0<x<Decimal('6e-8') for x in errors.values()),'bounds')
    for key in POTS:
        scopes = dict(panels(key,rows(SAVED/'energies.csv')))
        for name in ('public','all'):
            for field in ('core','all4'):
                for limit in (10,15,20,22):
                    def minimum(side):
                        group = [r for r in scopes[name] if (int(r[field])>=limit)==side]
                        if not group:
                            return ['','']
                        return [min(Decimal(r['E'])+sign*errors[r['ref']] for r in group)
                                for sign in (-1,1)]
                    u,v = minimum(False)
                    i,j = minimum(True)
                    gap = [i-v,j-u] if i!='' and u!='' else ['','']
                    yield [key,name,field,limit,u,v,i,j,*gap]


def ring_changes(states):
    for key in POTS:
        for start,end in (('D4i-i','D5i-i'),('D5i-i','D6i-i')):
            a,k,p = states[key,start]
            b,l,q = states[key,end]
            move = (raw_path(end)).read_text(encoding='utf8').split('move=')[1].split()[0]
            def ids(x):
                return ' '.join(map(str,sorted(x)))
            diff = ' '.join(f'{i}:{u or "-"}>{v or "-"}'
                            for i,(u,v) in enumerate(zip(k,l)) if u!=v)
            yield [key,start,end,move,int(reversals(a,b,move)),len(p),len(q),
                   ids(set(p)-set(q)),ids(set(q)-set(p)),diff]


def main():
    dest = OUT/'strict'
    dest.mkdir(exist_ok=True,parents=True)
    index,states = check()
    outputs = [('strict.csv','ref model source graphs all4 ice_types largest_component',index.values()),
               ('limits.csv','model pool field threshold u_lo u_hi i_lo i_hi G_lo G_hi',
                pooled_intervals()),
               ('rings.csv','model start end move graph_match before after lost gained labels',
                ring_changes(states))]
    for name,fields,table in outputs:
        write_csv(dest/name,fields,table)
        require(rows(dest/name)==rows(SAVED/name), name)
    print('strict OK',len(index))


if __name__=='__main__':
    main()
