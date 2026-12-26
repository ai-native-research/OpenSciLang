#!/usr/bin/env python3
"""Re-evaluate selected missing competitors and unsuccessful transfers.
Recover native XYZ with trials.py --extract, reprove all with prove.py --sets w.
dainuofei, CC BY 4.0.
"""
import argparse
from hashlib import sha256
from sources import OUT, POTS, rows, stored, frames, require, ROOT
from trials import SAVED, EXTRACT, operations, origin, model, kept
from bindings import bound
from verify import construct, evaluate, run_check, write_csv, get_info, water
from diagnostics import finite, core_at, describe


def starts(raw):
    cases = rows(SAVED/'selection.csv')
    digests = rows(SAVED/'digests.csv')
    blocks = list(frames(raw))
    points = list(water.read(raw))
    require(len(blocks)==len(points)==len(cases)==len(digests)>0,'witness count')
    for j,(s,d,block,(k,m)) in enumerate(zip(cases,digests,blocks,points),1):
        name,tag,code = s['source'],s['run'],s['move']
        ref = operations(tag)[int(s['id'])-1]
        meta = get_info(block)
        require(name==d['source']=='W'+str(j) and d['sha256']==sha256(block.encode()).hexdigest()
                and ref['move']==code==meta['move'] and code not in kept(tag)
                and origin(tag).name==s['start'] and s['model']==model(tag) and k==POTS[s['model']]
                and len(m)==150 and ref['graph_match']==s['graph_match'],name)
        report = water.report(m,k)
        rigid = [water.rigid(q)[0] for q in m]
        finite(*water.gradient(rigid,k))
        require(not report['errors'] and report['force']<5e-5 and
                abs(report['energy']-float(meta['E']))<2e-6 and
                str(report['core'])==ref['core']==s['core'] and
                len(core_at(rigid,3.5,True)[1])==int(s['all4']),name+' native')
        yield name,'audit',raw,j,block


def analyze(folder,raw,archive):
    inputs = list(starts(raw))
    records = evaluate(folder,inputs,archive)
    transitions = []
    for s in rows(SAVED/'selection.csv'):
        x = inputs[int(s['source'][1:])-1]
        meta = get_info(x[-1])
        for k in POTS:
            r, = [t for t in records if t['name']==s['source'] and t['model']==k]
            native = s['model']==k
            if native:
                require(abs(r['e']-float(meta['E']))<1e-5,(k,s))
            transitions.append([s['source'],k,'native' if native else 'transfer','w'+str(r['row']),
                                s['core'],r['core'],s['all4'],r['all4']])
    write_csv(folder/'transitions.csv','source model method ref before_core core before_all4 all4',transitions)
    write_csv(folder/'stability.csv','row model source max6_abs lambda7 max_fd_error rings4 rings5 rings6 '
              'D2A2 D2A2_core r34 core r36 all4 largest_component',
              ([r['row'],r['model'],r['name'],*describe(r['mols'],POTS[r['model']])] for r in records))
    run_check([raw,archive],folder/'check.txt')
    return records


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--relax',action='store_true',help='rebuild every selected endpoint in all three models')
    p.add_argument('--extracted',action='store_true',help='start from trials.py --extract output')
    args = p.parse_args()
    folder = OUT/('audit-relax' if args.relax else 'audit-saved')
    folder.mkdir(parents=True,exist_ok=True)
    raw = EXTRACT/'raw.xyz' if args.extracted else stored(SAVED/'raw.xyz')
    archive = construct(folder,list(starts(raw))) if args.relax else stored(SAVED/'frames.xyz')
    data = analyze(folder,raw,archive)
    require(len(bound('w'))==len(data),'bound records')
    for name in ('energies.csv','stability.csv','labels.csv','transitions.csv'):
        a,b = rows(folder/name),rows(SAVED/name)
        require(len(a)==len(b),name)
        for x,y in zip(a,b):
            for key in x:
                if key in ('max_grad','max6_abs','max_fd_error'):
                    finite(float(x[key]),float(y[key]))
                elif key in ('LJ12','LJ6','Coulomb','E','lambda7'):
                    tol = 2e-5 if args.relax else 2e-7
                    require(abs(float(x[key])-float(y[key]))<tol,(name,key,x[key],y[key]))
                else:
                    require(x[key]==y[key],(name,key,x[key],y[key]))
    # Only paths differ between storage and restored copies.
    text = (folder/'check.txt').read_text()
    for file in (raw,archive):
        text = text.replace(str(file.relative_to(ROOT))+':',str((SAVED/file.name).relative_to(ROOT))+':')
    if not args.relax:
        require(text==(SAVED/'check.txt').read_text(),'stock check')
    print('verified',len(data),'endpoints, XYZ byte-identical',
          archive.read_bytes()==stored(SAVED/'frames.xyz').read_bytes())


if __name__=='__main__':
    main()
