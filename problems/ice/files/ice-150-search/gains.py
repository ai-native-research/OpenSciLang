#!/usr/bin/env python3
"""Reconstruct and bound improvements in the broader hydrogen-flip experiment.
dainuofei, CC BY 4.0. Sources and exact scope in branches.md.
"""
import argparse
from collections import Counter
from decimal import Decimal as Q
from hashlib import sha256
import subprocess
import branches as b
import combo
import pools
import water
from diagnostics import core_at, finite
from sources import OUT, ROOT, HERE, POTS, frames, rows, require, compile_program
from trials import FIELDS, save
from verify import construct, evaluate, run_check, get_info

SAVED = b.SAVED/'gains'
DEST = OUT/'gains'
CONTROL = 'P-110-30-91-40-128-77-111.1'


def choose(folder,starts,first):
    h = b.load_reference()
    table = []
    prefix = 'Z' if first else 'Y'
    for info,ordered in b.unpack(folder,list(starts)):
        tag = info['tag']
        moves,_ = b.codes(tag,h,starts[tag][0])
        require(len(moves)==len(ordered) and
                sha256(''.join(m+'\n' for m in moves).encode()).hexdigest()==info['codes_sha256'],tag)
        done = set()
        for rank,row in enumerate(ordered,1):
            index,cost,c,a,_,_,_,flags = row
            new = []
            for j,(name,n) in enumerate(FIELDS):
                key = name+str(n)+('i' if (c if name=='core' else a)>=n else 'u')
                if flags & (1<<j) and key not in done:
                    done.add(key)
                    new.append(key)
            if new or cost==0:
                code = moves[index-1]
                reason = ' '.join((['lower'] if cost==0 else [])+new)
                table.append((prefix+str(len(table)+1),tag,code,rank,reason,row[1:]))
    if first:
        require(any(tag=='Tu' and code==CONTROL for _,tag,code,*_ in table),'control')
        table.append(('Z0','Tu',CONTROL,0,'one_arm',None))
    return table


def baseline():
    return {tag:(combo.source(tag),b.reference(tag),b.extended(tag[0])) for tag in b.TAGS}


def extract(folder,selected,starts):
    exe = b.binary()
    files = {}
    for tag,(initial,ref,limits) in starts.items():
        subset = [(key,move,values) for key,run,move,_,_,values in selected if tag==run and values]
        if not subset:
            continue
        codes = [move for key,move,values in subset]
        b.execute(exe,tag,folder,codes,initial)
        new,_ = b.trials(tag,codes,folder,ref,limits)
        for key,move,values in subset:
            require(new[move][1:]==values,key+' extraction')
            files[key] = folder/(tag+'-'+move+'.xyz')
    if any(s[0]=='Z0' for s in selected):
        ctrl = compile_program('onearm',HERE/'onearm.cpp')
        files['Z0'] = folder/'onearm.xyz'
        subprocess.run([ctrl,starts['Tu'][0],files['Z0']],cwd=ROOT,check=True)
    out = folder/'raw.xyz'
    out.write_bytes(b''.join(files[s[0]].read_bytes() for s in selected))
    return out


def changes(initial,code,mols):
    (_,m), = water.read(initial)
    edges = set(water.bonds(m))
    path = list(map(int,code.split('.')[0].split('-')[1:]))
    a,z = path[0],path[-1]
    outs,ins = Counter(x for x,y in edges),Counter(y for x,y in edges)
    if code.startswith('C'):
        path.append(a)
    target = edges.copy()
    for i,j in zip(path,path[1:]):
        target.remove((i,j))
        target.add((j,i))
    actual = set(water.bonds(mols))
    def string(subset):
        return ' '.join(f'{x}>{y}' for x,y in sorted(subset))
    return (outs[a],ins[a],outs[z],ins[z],string(target-actual),string(actual-target))


def inputs(raw,selected,starts,folder):
    data,details = [],[]
    for j,(s,block,(model,m)) in enumerate(zip(selected,frames(raw),water.read(raw),strict=True),1):
        name,tag,code,rank,reason,values = s
        initial,ref,limits = starts[tag]
        info = get_info(block)
        report = water.report(m,model)
        fixed = [water.rigid(x)[0] for x in m]
        finite(*water.gradient(fixed,model))
        require(model==POTS[tag[0]] and len(m)==150 and not report['errors'] and
                0<=report['force']<=5e-5 and abs(report['energy']-float(info['E']))<2e-6,name)
        c = report['core']
        a = len(core_at(fixed,all_inside=True)[1])
        difference = changes(initial,code,fixed)
        if values:
            require(info['move']==code and [c,a]==values[1:3] and
                    (not any(difference[-2:]))==bool(values[3]),name+' assignment')
        else:
            require(info['control']=='one_arm',name)
        details.append([name,tag,code,rank,reason,c,a,*difference,sha256(block.encode()).hexdigest()])
        data.append((name,'extended',raw,j,block))
    save(folder/'origins.csv','source tag move rank reason core all4 out_first in_first out_last '
         'in_last missing additional sha256',details)
    return data


def analyze(folder,data,raw,archive):
    records = evaluate(folder,data,archive)
    values = rows(folder/'energies.csv')
    joins = []
    for i,(v,t) in enumerate(zip(values,records,strict=True),1):
        name,_,_,_,original = data[(i-1)%len(data)]
        meta = get_info(original)
        if meta['model']==POTS[v['model']]:
            require(abs(float(meta['E'])-t['e'])<1e-5,(name,'native polish'))
        require(v['source']==name and v['row']==str(i),name)
        joins.append([i,name,v['model'],sha256(t['raw'].encode()).hexdigest()])
    save(folder/'hashes.csv','row source model sha256',joins)
    run_check([raw,archive],folder/'check.txt')


def proof(folder,archive,output,prior=None):
    from bindings import BOUNDS,DIGITS,confirm
    from local import certificate,upper
    from strict import verify_frame,B
    from certify import frames as parse
    table = []
    old = rows(prior/'local.csv') if prior else []
    for r,block,digest in zip(rows(folder/'energies.csv'),frames(archive),rows(folder/'hashes.csv'),strict=True):
        (_,atoms), = parse(block)
        key = [r[k] for k in ('row','source','model')]
        require(list(digest.values())==key+[sha256(block.encode()).hexdigest()],'hash')
        quantities,_ = certificate(block,r)
        _,_,group,_ = verify_frame(atoms,B('1e-6'))
        require(len(group)==int(r['all4']),'all4')
        if prior:
            ref = old[len(table)]
            require(list(ref.values())[:3]==key,'bounds')
            confirm(quantities,ref,r['row'])
        table.append([*key,*(upper(x,k) for x,k in zip(quantities,DIGITS))])
        print('certified',*key,flush=True)
    save(output/'local.csv','row source model '+' '.join(BOUNDS),table)


def append(groups,folder,prefix):
    original = {r['source']:r['tag'] for r in rows(folder/'origins.csv')}
    values = rows(folder/'energies.csv')
    hashes = rows(folder/'hashes.csv')
    for r,h,block,bound in zip(values,hashes,frames(folder/'frames.xyz'),rows(folder/'local.csv'),strict=True):
        ref = prefix+r['row']
        key = [r[k] for k in ('row','source','model')]
        require(key==list(h.values())[:3]==list(bound.values())[:3] and
                h['sha256']==sha256(block.encode()).hexdigest(),ref)
        meta = get_info(block)
        e,rad = Q(r['E']),Q(bound['table_error_upper'])
        require(0<rad<Q('6e-8') and meta['source']==r['source'] and meta['core']==r['core'] and
                meta['model']==POTS[r['model']] and abs(Q(meta['E'])-e)<Q('2e-6'),ref)
        groups[r['model']].append(dict(r,ref=ref,lo=e-rad,hi=e+rad,block=block,
                                       native=original[r['source']][0]==r['model']))
    return groups


def comparisons(groups,folder):
    table = []
    for k,all_rows in groups.items():
        base = [t for t in all_rows if t['ref'][0] in 'mslw']
        main = [t for t in all_rows if t['source']!='Z0']
        native = [t for t in main if t.get('native',True)]
        cases = [('native',native),('transfer',main),('control',all_rows)]
        require(len(base)==129,k)
        for field,n in FIELDS:
            for label,subset in cases:
                result = pools.pair(subset,field,n)
                table.append([k,label,field,n,len(subset),*result])
                if field=='core' and n==10:
                    print(k,label,len(subset),result[1],result[5],*result[-2:])
    save(folder/'pools.csv',pools.COLS,table)


def check(selected,starts,stored,dest,regenerate,certify):
    dest.mkdir(parents=True,exist_ok=True)
    raw = extract(dest,selected,starts) if regenerate else stored/'raw.xyz'
    cases = inputs(raw,selected,starts,dest)
    archive = construct(dest,cases) if regenerate else stored/'frames.xyz'
    analyze(dest,cases,raw,archive)
    for name in ('origins.csv','hashes.csv','energies.csv','labels.csv'):
        require(rows(dest/name)==rows(stored/name),name)
    w = (dest/'check.txt').read_text()
    for path in (raw,archive):
        w = w.replace(str(path.relative_to(ROOT))+':',str((stored/path.name).relative_to(ROOT))+':')
    require(w==(stored/'check.txt').read_text(),'water check')
    if certify:
        proof(dest,archive,dest,stored)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--relax',action='store_true')
    p.add_argument('--local',action='store_true')
    args = p.parse_args()
    initial = baseline()
    chosen = choose(b.SAVED,initial,True)
    check(chosen,initial,SAVED,DEST,args.relax,args.local)
    groups = append(pools.inputs(),SAVED,'z')
    comparisons(groups,DEST)
    require(rows(DEST/'pools.csv')==rows(SAVED/'pools.csv'),'interval comparisons')


if __name__=='__main__':
    main()
