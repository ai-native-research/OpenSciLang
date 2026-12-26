#!/usr/bin/env python3
"""Compare the guarded build against known endpoint bytes on short trajectories.
The original (unchecked) source is used only with explicit --former-source.
dainuofei, CC BY 4.0.
"""
import argparse
from hashlib import sha256
import math
import subprocess
import sys
from sources import (HERE, ROOT, OUT, raw_path, rows, frames, historical_program, verify_tools,
                     require, inventory, compile_program, cut_source, POTS)
import water

DIR = HERE/'data'/'guards'
DEST = OUT/'build-control'
IDS = ['H1u','H1i','E1i']


def check():
    path = DIR/'checked.xyz'
    blocks = list(frames(path))
    plan = {r['id']:r for r in rows('runs.csv')}
    for name,block,(model,mols),ref in zip(IDS,blocks,water.read(path),rows(DIR/'cases.csv'),strict=True):
        info = dict(p.split('=',1) for p in block.splitlines()[1].split() if '=' in p)
        kind = 'cut' if name=='E1i' else 'proposal'
        require(name==ref['run'] and info[kind]==ref['best'] and len(mols)==150 and
                plan[name]['seed']==info['seed']==ref['seed'] and model==POTS[plan[name]['model']]
                and sha256(block.encode()).hexdigest()==ref['sha256'],name+' archive')
        record = water.report(mols,model)
        e,g = water.gradient([water.rigid(a)[0] for a in mols],model)
        require(all(math.isfinite(x) for x in g) and abs(e-float(info['E']))<1e-6 and
                not record['errors'] and 0<=record['force']<5e-5 and
                (record['core']>=10)==name.endswith('i'),name+' geometry')
    actual = subprocess.check_output([sys.executable,'problems/ice/tools/water.py','check',
                                      path.relative_to(ROOT)],text=True,cwd=ROOT)
    require(actual==(DIR/'check.txt').read_text(),'water control')
    print(actual,end='')
    return blocks,plan


def repeat(blocks,plan,former):
    initial = {name:path for name,_,path,_,_ in inventory()}
    programs = {}
    mode = 'former' if former else 'guarded'
    todo = ['E1i'] if former else IDS
    matches = True
    for name in todo:
        r = plan[name]
        kind = r['method']
        if kind not in programs:
            source = historical_program(kind) if former else HERE/(kind+'.cpp')
            # Both arms of this control use the very same ordinary flags.
            programs[kind] = compile_program('compare-'+mode+'-'+kind,source)
        src = cut_source(r['start']) if name=='E1i' else initial[r['start']]
        output = DEST/(mode+'-'+name+'.xyz')
        extra = [r['steps_or_bound']] if name=='E1i' else ['96',r['temp']]
        cmd = [programs[kind],POTS[r['model']],src,output,r['rule'],r['seed'],*extra]
        text = subprocess.check_output(cmd,cwd=ROOT,text=True)
        print(mode,name,text,flush=True)
        end = text.splitlines()[-1].split()
        require(end[0]=='end' and end[1]==extra[0],name+' count')
        if not former:
            reject = text.splitlines()[-2].split()
            expected = 64-int(end[3]) if name=='E1i' else int(end[2])
            require(reject[0]=='reject' and sum(map(int,reject[2::2]))==expected,name+' rejection count')
        identical = output.read_bytes()==blocks[IDS.index(name)].encode()
        print(name,'matches guarded bytes',identical)
        if name=='E1i':
            print(name,'matches historical fast build',output.read_bytes()==raw_path(name).read_bytes())
        matches &= identical
    require(matches,'different ordinary-build output, examine log and local XYZ')


def main():
    p = argparse.ArgumentParser()
    opts = p.add_mutually_exclusive_group()
    opts.add_argument('--repeat',action='store_true')
    opts.add_argument('--former-source',action='store_true',
                      help='old code, ordinary arithmetic, E1i only, no new finite checks')
    args = p.parse_args()
    verify_tools()
    blocks,plan = check()
    if args.repeat or args.former_source:
        DEST.mkdir(parents=True,exist_ok=True)
        repeat(blocks,plan,args.former_source)


if __name__=='__main__':
    main()
