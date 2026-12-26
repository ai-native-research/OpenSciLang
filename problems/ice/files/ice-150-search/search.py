#!/usr/bin/env python3
"""Replay selected searches from archived or regenerated starting points.
The check of stored endpoints (verify.py) does not depend on this program.
dainuofei, CC BY 4.0.
"""
import argparse
import subprocess
from sources import (ROOT, historical_program, OUT, TOOLS, HERE, cut_source, POTS, compile_program, verify_tools, rows,
                     inventory, require)

verify_tools()
import water


def stock(run, src, prefix, model, historical):
    # The original experiments stopped at five CPU minutes. In a scratch
    # copy only, use their actual number of attempts so the stopping rule
    # can be replayed independently of processor speed.
    old = (TOOLS / 'search.cpp').read_text(encoding='utf8')
    limit = 'while (cpu() < minutes * 60) {'
    require(old.count(limit)==1, 'stock loop changed')
    fixed = 'while (tries < '+str(int(run['steps_or_bound']))+') {'
    cpp = OUT / 'fixed.cpp'
    cpp.write_text('// Based on OpenSciLang problems/ice/tools/search.cpp, Apache-2.0.\n'
                   '// Changed time limit to recorded step count.\n'+old.replace(limit,fixed),
                   encoding='utf8')
    exe = compile_program('fixed',cpp,historical)
    return [exe,'--n','150','--start',src,'--out',prefix.with_suffix('.xyz'),
            '--seed',run['seed'],'--temperature',run['temp'],'--minutes','5',
            '--model',model,'--core','yes' if int(run['rule'])>0 else 'no']


def report(path):
    (model, mols), = water.read(path)
    data = water.report(mols,model)
    require(not data['errors'] and data['force']<.01, data)
    return data


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--historical',action='store_true',
                    help='use original fast builds for S/H/E only, without current finite guards')
    ap.add_argument('--chain', action='store_true',
                    help='use a freshly generated parent whenever it was also selected')
    ap.add_argument('runs', nargs='*', default=['D1i'], help='IDs in runs.csv or all')
    a = ap.parse_args()
    plan = rows('runs.csv')
    work = {r['id']:r for r in rows('data/work.csv')}
    if a.historical:
        print('Historical S/H/E arithmetic: fast-math, incomplete finite checks. Replay only.')
    else:
        print('Ordinary floating point. Random-search trajectories may differ from the archive.')
    selected = set(a.runs)
    require(selected=={'all'} or selected <= {r['id'] for r in plan},'unknown run')
    sources = {name:path for name,_,path,_,_ in inventory()}
    dest = OUT/'repeat'
    dest.mkdir(exist_ok=True,parents=True)
    bins = {}
    regenerated = {}
    for run in plan:
        name,kind = run['id'],run['method']
        if selected!={'all'} and name not in selected:
            continue
        print('replaying', name, flush=True)
        model = POTS[run['model']]
        if kind=='erode':
            src = cut_source(run['start'])
        elif a.chain and run['start'] in regenerated:
            src = regenerated[run['start']]
            print('using regenerated',run['start'],flush=True)
        else:
            src = sources[run['start']]
        prefix = dest/name
        if kind=='stock':
            cmd = stock(run,src,prefix,model,a.historical)
        else:
            require(kind in ('hop','sweep','erode'),kind)
            if kind not in bins:
                fast = a.historical and kind!='sweep'
                srcfile = historical_program(kind) if fast else HERE/(kind+'.cpp')
                bins[kind] = compile_program(kind,srcfile,fast)
            cmd = [bins[kind],model,src]
            if kind=='hop':
                cmd += [prefix.with_suffix('.xyz'),run['rule'],run['seed'],
                        run['steps_or_bound'],run['temp']]
            if kind=='erode':
                cmd += [prefix.with_suffix('.xyz'),run['rule'],run['seed'],run['steps_or_bound']]
            if kind=='sweep':
                cmd += [prefix,*run['steps_or_bound'].split('+')]
                if name+'-both' in run['products'].split():
                    line = sources[name+'-both'].read_text(encoding='utf8').splitlines()[1]
                    witness, = [v[5:] for v in line.split() if v.startswith('move=')]
                    cmd.append(witness)
        with prefix.with_suffix('.log').open('w',encoding='utf8') as log:
            subprocess.run(cmd,cwd=ROOT,check=True,stdout=log)
        if kind!='stock':
            end = prefix.with_suffix('.log').read_text(encoding='utf8').splitlines()[-1].split()
            rec = work[name]
            calls = end[-2:-1] if kind=='sweep' else end[-3:-1]
            ref = [rec['exact_calls']] + ([] if kind=='sweep' else [rec['near_calls']])
            require(end[0]=='end' and end[1]==rec['n'],name+' incomplete run')
            if a.historical or kind=='sweep':
                require(calls==ref,name+' evaluation counts')
        for key in run['products'].split():
            r1 = report(sources[key])
            regenerated[key] = dest/(key+'.xyz')
            r2 = report(regenerated[key])
            identical = sources[key].read_bytes()==regenerated[key].read_bytes()
            print(key,water.line(r2),'byte-identical',identical, flush=True)
            require(r1['core']==r2['core'] and abs(r1['energy']-r2['energy'])<1e-5,
                    'Different trajectory. Inspect the local log, or verify.py for saved results.')
        if kind=='sweep':
            ref = rows('data/'+name+'.csv')
            got = rows(prefix.with_suffix('.csv'))
            require(ref==got,name+' sweep differs')


if __name__ == '__main__':
    main()
