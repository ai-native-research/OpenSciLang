#!/usr/bin/env python3
"""Re-prove all stored local bounds and compare, including late and screening data.
dainuofei, CC BY 4.0.
"""
import argparse
import time
from sources import OUT, rows, require
from bindings import BOUNDS, FOLDERS, bound, confirm
from local import B, certificate, controls, compare, constants, project, dot
from certify import frames, integer, UNIT
from strict import decide, verify_frame
from verify import write_csv, water


def larger_box(atoms):
    # The squared-distance difference is affine in the common coordinate
    # with both neighbours fixed. Optimize that coordinate at an endpoint,
    # then take worst independent neighbour coordinates, axis by axis.
    p = [tuple(map(integer,a)) for a in atoms[::3]]
    d,cut = UNIT//100000,7*UNIT//2
    near = []
    margins = []
    for i,x in enumerate(p):
        order = sorted((sum((v-a)**2 for v,a in zip(x,y)),j)
                       for j,y in enumerate(p) if i!=j)
        use = [j for r,j in order[:4] if r<cut**2]
        require(use,'isolated oxygen')
        for j in use:
            require(sum((abs(v-a)+2*d)**2 for v,a in zip(x,p[j]))<cut**2,'lost neighbour')
        for r,k in order[len(use):]:
            if sum(max(abs(v-b)-2*d,0)**2 for v,b in zip(x,p[k]))>cut**2:
                continue
            require(len(use)==4,'additional neighbour')
            for j in use:
                diff = sum(max((abs(q-a)+d)**2-max(abs(q-b)-d,0)**2 for q in (v-d,v+d))
                           for v,a,b in zip(x,p[j],p[k]))
                require(diff<0,(i,j,k))
                margins.append((diff,i,j,k))
        near.append(set(use))
    raw = [list(map(float,t)) for t in atoms]
    m = [raw[i:i+3] for i in range(0,len(raw),3)]
    require(near==list(map(set,water.neighbours(m))) and
            decide(p,near,B('1e-5'))==water.ice(m),'m230 default box')
    print('m230 verified 1e-5, worst retained vs possible challenger',
          max(margins),'in units of 1e-24 A^2')


def electrostatics(atoms,r):
    # The m208 Coulomb column is very near a decimal rounding midpoint.
    require((r['model'],r['source'])==('I','H4i'),'m208')
    q,d,_,_ = constants('I')
    charges = [q,q,-2*q]
    points = [[origin+v for v in arm[1:]] for origin,arm in project(atoms,d)]
    value = B(0)
    for i,sites in enumerate(points):
        for other in points[:i]:
            for a,x in zip(charges,sites):
                for b,y in zip(charges,other):
                    value += a*b*dot(x-y,x-y).rsqrt()
    value *= B('1389.3526')
    require(abs(value-B(r['Coulomb']))<B('5e-8'),'m208 rounding')
    print('m208 Coulomb',value.str(25))


def strict_record(ref,atoms,v):
    _,kinds,group,graphs = verify_frame(atoms,B('1e-6'))
    require(len(group)==int(v['all4']),ref+' strict')
    return [ref,v['model'],v['source'],graphs,len(group),
            ' '.join(f'{j}:{s}' for j,s in enumerate(kinds) if s),' '.join(map(str,group))]


def prove(tag,folder):
    data = bound(tag)
    intervals = {}
    table = []
    exact = 0
    path = 'data/extra/strict.csv' if tag in 'ms' else 'data/audit/strict.csv'
    reference = [list(r.values()) for r in rows(path) if r['ref'].startswith(tag)]
    require(len(reference)==len(data),tag+' strict frame count')
    for ref,block,v,b in data:
        items,energy = certificate(block,v,contact=(ref=='m79'))
        (_,atoms), = frames(block)
        require(list(map(str,strict_record(ref,atoms,v)))==reference[len(table)],ref+' strict labels')
        if ref=='m230':
            larger_box(atoms)
        if ref=='m208':
            electrostatics(atoms,v)
        decimals = confirm(items,b,ref)
        intervals[v['row']] = energy
        exact += int(decimals==[b[name] for name in BOUNDS])
        table.append([ref,v['model'],v['source'],v['core'],v['all4'],*decimals])
        if len(table)%10==0:
            print('verified',ref,flush=True)
    if tag=='m':
        compare(intervals,rows('data/energies.csv'),rows('data/gaps.csv'))
    write_csv(folder/(tag+'.csv'),'ref model source core all4 '+' '.join(BOUNDS),table)
    print(tag,len(table),'sets of five bounds verified, identical decimals',exact,flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--sets',default='mslw',help='one or more of m, s, l, w, concatenated')
    args = p.parse_args()
    require(args.sets and set(args.sets)<=set(FOLDERS),'sets')
    dest = OUT/'proofs'
    dest.mkdir(exist_ok=True,parents=True)
    start = time.process_time()
    controls()
    for tag in args.sets:
        prove(tag,dest)
    print('CPU seconds',time.process_time()-start)


if __name__=='__main__':
    main()
