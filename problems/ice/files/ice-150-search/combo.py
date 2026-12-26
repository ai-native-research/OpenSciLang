#!/usr/bin/env python3
"""Enumerate independent path/cycle pairs for six local minima.
Replay uses the compiler, while inspection requires only Python stdlib.
dainuofei, CC BY 4.0.
"""
import argparse
import csv
import gzip
from hashlib import sha256
import subprocess
import sys
from sources import stored, ROOT, POTS, OUT, HERE, verify_tools, compile_program, frames, rows, require
verify_tools()
import water

ARCHIVE = HERE/'data'/'combo'
SCHEDULE = [k+s for k in 'IVT' for s in 'iu']
FIELDS = 'core lower gain changed graph_match'.split()
LOG = ['n','failed','lower','gain','changed','matched','exact_calls','cpu_s']


def source(tag):
    return HERE/(POTS[tag[0]]+'-n150-'+tag[-1]+'.xyz')


def codes(tag):
    # Generate paths and cycles independently by layers. Validate against
    # the list of single moves previously tested at the same minimum.
    (_,m), = water.read(source(tag))
    bonds = water.bonds(m)
    adj = [set() for _ in m]
    incoming = [0]*len(m)
    for i,j in bonds:
        adj[i].add(j)
        incoming[j]+=1
    level = [(i,) for i in range(len(m))]
    moves = {}
    for depth in range(1,11):
        following = []
        for p in level:
            i = p[0]
            for j in adj[p[-1]]:
                if j==i and depth>=3 and i==min(p):
                    moves['C-'+'-'.join(map(str,p))] = (depth,set(p))
                if j in p:
                    continue
                q = p+(j,)
                if (len(adj[i]),incoming[i],len(adj[j]),incoming[j])==(2,1,1,2):
                    moves['P-'+'-'.join(map(str,q))] = (depth,set(q))
                if depth<10:
                    following.append(q)
        level = following
    singles = 'D'+str(6+'TVI'.index(tag[0]))+tag[1]
    require(set(moves)=={r['move'] for r in rows('data/'+singles+'.csv')},singles)
    cycles = [(c,n,v) for c,(n,v) in moves.items() if c.startswith('C')]
    return sorted(p+'+'+c for p,(n,v) in moves.items() if p.startswith('P') and n<=7
                  for c,l,w in cycles if n+l<=10 and v.isdisjoint(w))


def winners():
    return {r['model']:r for r in rows('data/gaps.csv') if r['through']=='variants'}


def control(exe,d):
    r, = [r for r in rows('data/energies.csv') if r['model']=='T' and r['source']=='H17u']
    move = 'P-72-21-61-86-91-136+C-20-56-116-68-99'
    start = d/'control-input.xyz'
    start.write_text(list(frames(stored('data/frames.xyz')))[int(r['row'])-1],encoding='utf8')
    prefix = d/'control'
    result = subprocess.run([exe,'tip4p',start,prefix,r['E'],winners()['T']['E_i'],move],
                            cwd=ROOT,check=True,capture_output=True,text=True)
    require(result.stdout.split()[:7]==['end','1','0','1','1','0','1'],'positive control')
    (model,mols), = water.read(d/'control-u.xyz')
    e = water.report(mols,model)
    require(not e['errors'] and e['force']<5e-5 and e['core']==0
            and abs(e['energy']-float(winners()['T']['E_u']))<2e-5,'control minimum')
    print('recovered D5u-u from H17u',result.stdout.strip(),flush=True)


def reproduce(tag,d,exe):
    table = winners()[tag[0]]
    prefix = d/tag
    cmd = [exe,POTS[tag[0]],source(tag),prefix,table['E_u'],table['E_i']]
    print('starting',tag,flush=True)
    with prefix.with_suffix('.log').open('w',encoding='utf8') as fp:
        subprocess.run(cmd,cwd=ROOT,stdout=fp,check=True)
    print(tag,' '.join(summary(tag,d)),flush=True)


def summary(tag,d):
    end = (d/(tag+'.log')).read_text(encoding='utf8').splitlines()[-1].split()
    require(end[0]=='end' and len(end)==len(LOG)+1,tag)
    return end[1:]


def digest(data):
    return sha256(''.join(','.join(r)+'\n' for r in data).encode('ascii')).hexdigest()


def read_table(tag,d=None):
    names = codes(tag)
    if d is not None:
        full = rows(d/(tag+'.csv'))
        require(len(full)==len(names) and sorted(r['move'] for r in full)==names,tag)
        data = sorted([[r['move'],*(r[k] for k in FIELDS)] for r in full])
        stats = summary(tag,d)
    else:
        with gzip.open(ARCHIVE/(tag+'.csv.gz'),'rt',encoding='ascii',newline='') as stream:
            values = list(csv.reader(stream))
        require(values[0]==FIELDS and len(names)==len(values)-1,tag)
        data = [[m,*r] for m,r in zip(names,values[1:])]
        entry, = [r for r in rows(ARCHIVE/'runs.csv') if r['tag']==tag]
        stats = [entry[k] for k in LOG]
        require(digest(data)==entry['sha256'],tag+' digest')
    ok = [r for r in data if r[1]!='-1']
    for r in ok:
        require(0<=int(r[1])<=150 and all(k in ('0','1') for k in r[2:]),r)
        require((int(r[1])>=10)!=(tag[1]=='i') if r[4]=='1'
                else (int(r[1])>=10)==(tag[1]=='i'),r)
    counts = [len(data),len(data)-len(ok),*(sum(int(r[k]) for r in ok) for k in range(2,6))]
    require(list(map(int,stats[:6]))==counts,tag+' counts')
    return data


def main():
    p = argparse.ArgumentParser()
    g = p.add_mutually_exclusive_group()
    g.add_argument('--repeat',choices=(*SCHEDULE,'all','i','u','control'))
    g.add_argument('--show',choices=SCHEDULE)
    args = p.parse_args()
    if args.show:
        writer = csv.writer(sys.stdout,lineterminator='\n')
        writer.writerow(['move',*FIELDS])
        writer.writerows(read_table(args.show))
        return
    if not args.repeat:
        for tag in SCHEDULE:
            print(tag,len(read_table(tag)),'combinations verified')
        return
    d = OUT/('combo-'+args.repeat)
    d.mkdir(parents=True,exist_ok=True)
    exe = compile_program('combo-'+args.repeat+'.bin',HERE/'combo.cpp',False)
    control(exe,d)
    for tag in SCHEDULE:
        if args.repeat not in (tag,'all',tag[1]):
            continue
        reproduce(tag,d,exe)
        new = read_table(tag,d)
        if (ARCHIVE/(tag+'.csv.gz')).exists():
            require(read_table(tag)==new,tag+' outcomes differ')


if __name__=='__main__':
    main()
