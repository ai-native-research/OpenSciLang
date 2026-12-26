#!/usr/bin/env python3
"""Matched enumeration on the two #388 starting structures and its six endpoints.
Same 150-water solver, no greedy rounds. dainuofei, CC BY 4.0.
"""
import argparse
from collections import defaultdict
import csv
import gzip
from hashlib import sha256
import io
import branches as b
import recent as r
from sources import OUT,require,rows,frames,stored
from trials import save
from verify import run_check,get_info
from diagnostics import core_at,finite
import water

SAVED = r.SAVED/'rings'
DEST = OUT/'rings'


def starts(dest):
    dest.mkdir(exist_ok=True,parents=True)
    items = []
    for folder,names in [(b.HERE/'data/extra',('n150-ice-B-s2','n150-noice-A-s2')),
                         (r.SAVED,('Fi1','Fi2','Fi3','Fu1','Fu2','Fu3'))]:
        archive = list(frames(stored(folder/'frames.xyz')))
        table = rows(folder/'energies.csv')
        for name in names:
            v, = [v for v in table if v['source']==name and v['model']=='T']
            text = archive[int(v['row'])-1]
            meta = get_info(text)
            require(meta['model']=='tip4p' and meta['source']==name and meta['core']==v['core'] and
                    abs(float(meta['E'])-float(v['E']))<2e-6,name)
            tag = 'T'+name
            start = dest/(tag+'-start.xyz')
            start.write_text(text)
            items.append((tag,start,v))
    return items


def inventory(start,h):
    names,core = b.codes('Ti',h,start)
    return [c for c in names if c[0]=='C' and c.count('-')<=10],core


def generate(dest,replay=True):
    h = b.load_reference()
    exe = b.binary() if replay else None
    work,table,selected = [],[],[]
    for tag,path,v in starts(dest):
        names,_ = inventory(path,h)
        require(names,tag+' empty')
        if replay:
            b.execute(exe,tag,dest,names,path)
        result,info = b.trials(tag,names,dest,v['E'])
        work.append(info)
        for j,t in enumerate(b.pack(names,result)):
            code = names[t[0]-1]
            table.append([tag,code,*t[1:]])
            if not j and t[1]==0:
                selected.append((dest/(tag+'-'+code+'.xyz')).read_bytes())
    data = io.StringIO()
    w = csv.writer(data,lineterminator='\n')
    w.writerow('tag code band core all4 graph_match assignment_match flags118 flags129'.split())
    w.writerows(table)
    (dest/'outcomes.csv.gz').write_bytes(gzip.compress(data.getvalue().encode(),mtime=0))
    save(dest/'runs.csv','tag n failed exact_calls cpu_s max_dE max_grad max_dgrad codes_sha256',work)
    (dest/'lower.xyz').write_bytes(b''.join(selected))


def describe(folder,output):
    h = b.load_reference()
    groups = defaultdict(list)
    with gzip.open(folder/'outcomes.csv.gz','rt') as fp:
        for row in csv.DictReader(fp):
            groups[row['tag']].append(row)
    stats,detail,top = [],[],[]
    best = list(water.read(folder/'lower.xyz'))
    selected = list(frames(folder/'lower.xyz'))
    ranking = []
    for (tag,path,v),run in zip(starts(output),rows(folder/'runs.csv'),strict=True):
        names,core = inventory(path,h)
        digest = sha256(''.join(m+'\n' for m in names).encode()).hexdigest()
        group = groups[tag]
        require(tag==run['tag'] and len(group)==int(run['n']) and run['failed']=='0' and
                digest==run['codes_sha256'] and names==sorted(t['code'] for t in group),tag+' moves')
        require(0<=float(run['max_dE'])<=1e-7 and 0<=float(run['max_grad'])<=5e-5 and
                0<=float(run['max_dgrad'])<=1e-8,tag+' guards')
        by_length = defaultdict(list)
        for t in group:
            route = [int(x) for x in t['code'].split('-')[1:]]
            overlap = len(set(route)&core)
            where = 'none' if not overlap else 'all' if overlap==len(route) else 'some'
            by_length[len(route),where].append(t)
            require(t['graph_match'] in ('0','1') and t['assignment_match'] in ('0','1') and
                    0<=int(t['core'])<=150 and 0<=int(t['all4'])<=150 and
                    0<=int(t['flags129'])<=int(t['flags118'])<256,tag)
        bands = [int(t['band']) for t in group]
        require(sorted(bands)==bands and 0<=min(bands)<=max(bands)<=8,tag+' bins')
        lower = [t for t in group if t['band']=='0']
        side = int(v['core'])>=10
        changed = lambda t:(int(t['core'])>=10)!=side
        stats.append([tag,len(group),len(lower),sum(map(changed,lower)),sum(map(changed,group)),
                      sum(t['flags129']!='0' for t in group),sum(t['graph_match']=='1' for t in group)])
        for key,sub in sorted(by_length.items()):
            detail.append([tag,*key,len(sub),sum(t['graph_match']=='1' for t in sub),
                           *(sum(t['band']==str(j) for t in sub) for j in range(9))])
        if lower:
            pos = len(top)
            model,m = best[pos]
            meta = get_info(selected[pos])
            rep = water.report(m,model)
            fixed = [water.rigid(x)[0] for x in m]
            finite(*water.gradient(fixed,model))
            require(model=='tip4p' and meta['move']==lower[0]['code'] and not rep['errors'] and
                    rep['force']<5e-5 and str(rep['core'])==lower[0]['core'] and
                    len(core_at(fixed,all_inside=True)[1])==int(lower[0]['all4']) and
                    abs(rep['energy']-float(meta['E']))<2e-6 and
                    rep['energy']<float(v['E'])-1e-5,tag+' best')
            top.append([tag,pos+1,meta['move'],rep['core'],lower[0]['all4'],
                        format(rep['energy']-float(v['E']),'.6f')])
        ranking.append(tag)
    require(len(top)==len(best)==len(selected) and set(groups)==set(ranking),'groups')
    run_check([folder/'lower.xyz'],output/'lower-check.txt')
    save(output/'summary.csv','tag n lower lower_changed changed hit129 graph_match',stats)
    save(output/'costs.csv','tag length contact n edges '+' '.join(f'b{j}' for j in range(9)),detail)
    save(output/'best.csv','tag row move core all4 difference',top)
    for row in stats:
        print('rings',*row)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--replay',action='store_true')
    args = p.parse_args()
    DEST.mkdir(exist_ok=True,parents=True)
    if args.replay:
        generate(DEST)
        with gzip.open(DEST/'outcomes.csv.gz','rb') as a,gzip.open(SAVED/'outcomes.csv.gz','rb') as c:
            require(a.read()==c.read(),'outcomes')
        require((DEST/'lower.xyz').read_bytes()==(SAVED/'lower.xyz').read_bytes(),'coordinates')
        for old,new in zip(rows(SAVED/'runs.csv'),rows(DEST/'runs.csv'),strict=True):
            require(old['exact_calls']==new['exact_calls'],'evaluation count')
    describe(SAVED,DEST)
    for name in ('best.csv','summary.csv','costs.csv','lower-check.txt'):
        require((DEST/name).read_text()==(SAVED/name).read_text(),name)


if __name__=='__main__':
    main()
