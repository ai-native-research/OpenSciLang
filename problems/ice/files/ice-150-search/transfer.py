#!/usr/bin/env python3
"""Fixed paired comparison for 140 and 160 waters, distinct from the 150 archive.
Use GavinNull's starts and Ephemeral6's outputs, always reclassify after relaxation.
See branches.md. dainuofei, CC BY 4.0.
"""
import argparse
from decimal import Decimal
from hashlib import sha256
import subprocess
from accepted import cases
from branches import SAVED
from diagnostics import core_at, finite, pair_terms
from sources import OUT, HERE, FILES, ROOT, compile_program, POTS, frames, rows, stored, require, verify_tools
from trials import save
from verify import run_check, get_info
import water

DEST = OUT/'transfer'
ARCHIVE = 'transfers.xyz'


def catalogue():
    lookup = {}
    for n,seed,side,path,end,_ in cases():
        if n==90:
            continue
        for stage,f in [('before',path),('s'+str(seed),end)]:
            name = f'n{n}-{stage}-{side}'
            if name in lookup:
                require(lookup[name][3]==f,'inconsistent repeated start')
            lookup[name] = (n,stage,side,f)
    require(len(lookup)==10,'upstream file count')
    return lookup


def targets():
    for key in 'VI':
        for name,case in catalogue().items():
            yield key,name,case


def relax(folder):
    exe = compile_program('transfer-test',HERE/'polish.cpp')
    archive = folder/ARCHIVE
    calls = 0
    with archive.open('w') as output:
        for key,name,(_,_,_,path) in targets():
            item = folder/'single.xyz'
            e,g,c,count,_ = subprocess.check_output(
                [exe,POTS[key],path,item],cwd=ROOT,text=True).split()
            finite(float(e),float(g))
            require(0<=float(g)<5e-6,name)
            calls += int(count)
            lines = item.read_text().splitlines()
            lines[1] += ' source='+name+' core='+c
            output.write('\n'.join(lines)+'\n')
    print('transfer full gradient calls',calls)
    return archive


def score(m,model,n,limit):
    require(len(m)==n,n)
    r = water.report(m,model)
    fixed = [water.rigid(a)[0] for a in m]
    finite(*water.gradient(fixed,model))
    require(not r['errors'] and 0<=r['force']<limit and
            len(core_at(m)[1])==r['core'] and
            abs(sum(pair_terms(fixed,model,False))-r['energy'])<1e-6,'transfer check')
    return [r['core'],len(core_at(m,all_inside=True)[1]),format(r['energy'],'.7f')]


def compare(scores):
    table = []
    for n in (140,160):
        for key in 'TVI':
            for field in ('core','all4'):
                for level in (10,15,20):
                    for case in (('before','s7') if n==140 else ('before','s7','s8','both')):
                        sub = [r for r in scores if int(r['n'])==n and r['model']==key and
                               (r['stage']==case or (case=='both' and r['stage']!='before'))]
                        require(len(sub)==(4 if case=='both' else 2),case)
                        chosen = []
                        for yes in (False,True):
                            options = [(Decimal(r['E']),r['source']) for r in sub if
                                       (int(r[field])>=level)==yes]
                            chosen.append(min(options) if options else (None,''))
                        u,i = chosen
                        gap = i[0]-u[0] if u[1] and i[1] else ''
                        table.append([n,key,case,field,level,u[1],i[1],gap])
    return table


def analyze(folder,archive):
    records = []
    paths = []
    for name,(n,stage,side,path) in catalogue().items():
        (m,mols), = water.read(path)
        require(m=='tip4p',name)
        digest = sha256(path.read_text().encode()).hexdigest()
        paths.append(path)
        records.append(['T','',name,n,stage,side,path.relative_to(FILES).as_posix(),digest,
                        *score(mols,m,n,.01)])
    values = list(water.read(archive))
    for pos,((m,mols),block,(key,name,(n,stage,side,path))) in enumerate(
            zip(values,frames(archive),targets(),strict=True),1):
        c,a,e = score(mols,m,n,5e-6)
        meta = get_info(block)
        require(POTS[key]==m and meta['source']==name and meta['core']==str(c)
                and abs(float(e)-float(meta['E']))<2e-6,name)
        records.append([key,pos,name,n,stage,side,ARCHIVE,sha256(block.encode()).hexdigest(),c,a,e])
    save(folder/'transfers.csv','model row source n stage original_side file sha256 core all4 E',records)
    save(folder/'comparisons.csv','n model case field threshold u i G',compare(rows(folder/'transfers.csv')))
    run_check([*paths,archive],folder/'transfer-check.txt')


def certify(folder,archive,output,reference=None):
    from local import certificate,upper
    from strict import verify_frame,B
    from certify import frames as parse
    from bindings import confirm,BOUNDS,DIGITS
    table = []
    stored_bounds = rows(reference/'transfer-bounds.csv') if reference else []
    for j,(r,block) in enumerate(zip(rows(folder/'transfers.csv')[10:],frames(archive),strict=True),1):
        require(int(r['row'])==j and r['sha256']==sha256(block.encode()).hexdigest(),j)
        n = int(r['n'])
        require(n in (140,160),n)
        quantities,_ = certificate(block,r,size=n)
        (_,atoms), = parse(block)
        _,_,group,_ = verify_frame(atoms,B('1e-6'))
        require(len(group)==int(r['all4']),j)
        row = [r[k] for k in ('row','model','source','n','core','all4','sha256')]
        if reference:
            bound = stored_bounds[j-1]
            require(row==list(bound.values())[:7],j)
            confirm(quantities,bound,j)
        table.append([*row,*(upper(x,k) for x,k in zip(quantities,DIGITS))])
        print('bounds',j,r['source'],flush=True)
    require(len(table)==20 and (not reference or len(stored_bounds)==20),'bounds')
    save(output/'transfer-bounds.csv','row model source n core all4 sha256 '+' '.join(BOUNDS),table)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--relax',action='store_true')
    p.add_argument('--local',action='store_true')
    args = p.parse_args()
    verify_tools()
    DEST.mkdir(exist_ok=True,parents=True)
    archive = relax(DEST) if args.relax else stored(SAVED/ARCHIVE)
    analyze(DEST,archive)
    if args.relax:
        print('fresh frames identical',archive.read_bytes()==stored(SAVED/ARCHIVE).read_bytes())
    for name in ('transfers.csv','comparisons.csv'):
        require(rows(DEST/name)==rows(SAVED/name),name)
    x = (DEST/'transfer-check.txt').read_text()
    y = (SAVED/'transfer-check.txt').read_text()
    require(x.replace(str(archive.relative_to(ROOT))+':',str((SAVED/ARCHIVE).relative_to(ROOT))+':')==y,
            'water check')
    if args.local:
        certify(DEST,archive,DEST,SAVED)
    print('checked 10 starts and 20 derived frames')


if __name__=='__main__':
    main()
