#!/usr/bin/env python3
"""Separate update for Ephemeral6 #388. All six sources retained.
Read referenced programs before use. dainuofei, CC BY 4.0.
"""
import argparse
from decimal import Decimal as Q
from hashlib import sha256
import json
import subprocess
import sys
import numpy as np
from sources import FILES, ROOT, BASE, TOOLS, OUT, HERE, frames, require, rows, compile_program
import water
import branches as b
import gains as g
import follow
import accepted
import pools
from trials import SWEEPS,save,FIELDS
from verify import construct,evaluate,get_info,run_check
from diagnostics import finite,core_at

RECENT = FILES/'20261226-181827-ephemeral6-5432'
PARENT = accepted.R297/'r2'
SAVED = HERE/'data'/'recent'
DEST = OUT/'recent'


def cases():
    for side in ('ice','noice'):
        base = PARENT/('n150-'+side+('-B' if side=='ice' else '-A')+'-s2.xyz')
        for seed in range(1,4):
            suffix = f'tip4p-n150-{side}-seed{seed}'
            yield 150,seed,side,base,RECENT/(suffix+'.xyz'),RECENT/'logs'/('greedy-'+suffix+'.json')


def check_reference():
    h = b.load_reference()
    files = [r[4] for r in cases()]
    files.extend([list(cases())[0][3],list(cases())[3][3],b.UP/'tip4p-n160-ice.xyz',
                  b.UP/'tip4p-n140-noice.xyz',BASE/'n12.xyz',BASE/'n20.xyz'])
    text = subprocess.check_output([sys.executable,TOOLS/'water.py','check',
                                    *(p.relative_to(ROOT) for p in files)],text=True,cwd=ROOT)
    require(text.splitlines()==(RECENT/'water-check.txt').read_text().splitlines(),'12 reference checks')
    for path,line in zip(files,(RECENT/'control.txt').read_text().splitlines(),strict=True):
        model,xyz = h.read(path)
        e,grad = h.energy_grad(h.rigid(xyz),model)
        finite(e,grad)
        require(path.name==line.split(':')[0] and f'E(numpy) {e:.4f} ' in line,path.name)
    script = RECENT/'analyze.py'
    digest = sha256(script.read_text().encode()).hexdigest()
    require(digest=='26a570f39ccfb8259759c3b5d4979e18892868f5163edb747e7a2d03718991ff','analyze.py')
    out = subprocess.check_output([sys.executable,script],text=True,cwd=ROOT)
    require(out.splitlines()==(RECENT/'summary.txt').read_text().splitlines(),'published summary')
    for n,rounds in ((12,20),(20,40)):
        log = json.loads((RECENT/'logs'/f'greedy-neg-n{n}.json').read_text())
        require(len(log['rounds'])==rounds and not any(x['accepted'] for x in log['rounds'])
                and log['E_start_relaxed']==log['E_final'],n)
    print('checked upstream energies, summary and negative logs')


def accepted_steps(dest):
    h = b.load_reference()
    accepted.DEST.mkdir(exist_ok=True,parents=True)
    exe = compile_program('accepted-recent',HERE/'polish.cpp')
    table = []
    for case in cases():
        table.extend(accepted.run(exe,h,case))
    save(dest/'accepted.csv','n seed side round occurrences first_try code core_intersection',table)


def collect(dest):
    table,log = [],[]
    for n,seed,side,initial,path,journal in cases():
        name = ('Fi' if side=='ice' else 'Fu')+str(seed)
        block, = frames(path)
        (model,m), = water.read(path)
        r = water.report(m,model)
        require(model=='tip4p' and len(m)==n and not r['errors'] and 0<=r['force']<.01,name)
        meta = json.loads(journal.read_text())
        require(meta['file']==initial.name and abs(r['energy']-meta['E_final'])<2e-6,name)
        table.append((name,'recent388',path,1,block))
        log.append([name,'Ti' if side=='ice' else 'Tu',seed,path.name,sha256(block.encode()).hexdigest(),
                    r['core'],len(core_at(m,all_inside=True)[1]),len(meta['rounds']),
                    sum(x['accepted'] for x in meta['rounds'])])
    save(dest/'origins.csv','source tag seed path sha256_lf core all4 rounds accepted',log)
    return table


def analyze(dest,data,archive):
    records = evaluate(dest,data,archive)
    table = []
    for j,t in enumerate(records,1):
        name,_,_,_,source = data[(j-1)%6]
        require(t['name']==name,name)
        if j<=6:
            require(abs(t['e']-float(get_info(source)['E']))<1e-5,name+' native')
        table.append([j,name,t['model'],sha256(t['raw'].encode()).hexdigest()])
    save(dest/'hashes.csv','row source model sha256',table)
    run_check([*(t[2] for t in data),archive],dest/'check.txt')


def combine(folder):
    group = g.append(pools.inputs(),SAVED,'f')
    g.append(group,g.SAVED,'z')
    more = follow.SAVED/'gains'
    if more.exists():
        g.append(group,more,'y')
    roots = pools.ancestry()
    table = []
    for k,records in group.items():
        public = [r for r in records if r['stage'] in ('old','recent','round1','round2','late','recent388')]
        base = [r for r in records if r['ref'][0] in 'mslf']
        audit = [r for r in records if r['ref'][0] in 'mslfw']
        before = [r for r in records if r['source'] in ('n150-ice-B-s2','n150-noice-A-s2')]
        new = [r for r in records if r['ref'][0]=='f']
        all_selected = [r for r in records if r['source']!='Z0']
        require([len(x) for x in (public,base,audit,before,new)]==[61,124,135,2,6],k)
        tests = [('B-A',before)]
        for seed in (1,2,3):
            tests.append(('seed'+str(seed),[r for r in new if r['source'].endswith(str(seed))]))
        tests += [('six',new),('public61',public),('base124',base),('audit135',audit),
                  ('all',all_selected),('control',records)]
        for subset,label in ((base,'base124'),(all_selected,'all')):
            # The new 150-water branch was generated at m anchors. Use the
            # named first-round side for Z, and that parent's ancestry for Y.
            origin = {r['source']:roots.get(r['source']) for r in subset}
            for r in rows(HERE/'data/audit/selection.csv'):
                tag = r['run']
                parent = (SWEEPS[tag]['start'] if tag in SWEEPS else
                          b.combo.winners()[tag[0]]['source_'+tag[1]])
                origin[r['source']] = origin.get(parent)
            starts = {r['tag']:r['source'] for r in rows(follow.SAVED/'starts.csv')}
            for file in (g.SAVED,more):
                if not file.exists():
                    continue
                for r in rows(file/'origins.csv'):
                    tag = r['tag']
                    parent = b.combo.winners()[tag[0]]['source_'+tag[1]] if file==g.SAVED else starts[tag]
                    origin[r['source']] = origin.get(parent)
            kept = [r for r in subset if origin.get(r['source'])!='E1i']
            if label=='base124':
                require(len(kept)==104,k+' omitted')
            tests.append((label+'-omit-E1i',kept))
        for name,sub in tests:
            for field,n in FIELDS:
                result = pools.pair(sub,field,n)
                table.append([k,name,field,n,len(sub),*result])
                if field=='core' and n==10:
                    print(k,name,len(sub),result[1],result[5],*result[-2:])
    save(folder/'pools.csv',pools.COLS,table)
    margins = []
    for key in 'fzy':
        sub = [t for t in group['T'] if t['ref'].startswith(key)]
        if not sub:
            continue
        lowest = min(sub,key=lambda t:t['lo'])
        high, = {Q(t['screen_high']) for t in rows('data/extra/window.csv')}
        margins.append([key,len(sub),lowest['ref'],lowest['lo'],high,lowest['lo']-high])
        require(lowest['lo']>high,key+' enters narrow window')
    save(folder/'window.csv','set n first lower screen_high margin',margins)


def main():
    p = argparse.ArgumentParser()
    for flag in ('local','relax','accepted'):
        p.add_argument('--'+flag,action='store_true')
    args = p.parse_args()
    DEST.mkdir(exist_ok=True,parents=True)
    check_reference()
    data = collect(DEST)
    archive = construct(DEST,data) if args.relax else SAVED/'frames.xyz'
    analyze(DEST,data,archive)
    for name in ('origins.csv','energies.csv','labels.csv','hashes.csv'):
        require(rows(DEST/name)==rows(SAVED/name),name)
    text = (DEST/'check.txt').read_text().replace(str(archive.relative_to(ROOT))+':',
                                str((SAVED/'frames.xyz').relative_to(ROOT))+':')
    require(text==(SAVED/'check.txt').read_text(),'check')
    if args.local:
        g.proof(DEST,archive,DEST,SAVED)
    if args.accepted:
        accepted_steps(DEST)
        require(rows(DEST/'accepted.csv')==rows(SAVED/'accepted.csv'),'steps')
    combine(DEST)
    for name in ('pools.csv','window.csv'):
        require(rows(DEST/name)==rows(SAVED/name),'updated comparisons '+name)


if __name__=='__main__':
    main()
