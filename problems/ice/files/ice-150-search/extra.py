#!/usr/bin/env python3
"""Supplement after the main search: GavinNull PR #297 and continuations.
Read only deposited XYZ and CSV. No network or PR scripts. dainuofei, CC BY 4.0.
"""
import argparse
from bindings import bound, confirm
from decimal import Decimal
import hashlib
import subprocess
import time
from sources import ROOT, historical_program, stored, HERE, OUT, POTS, frames, rows, require, compile_program
from verify import logical_output, construct, evaluate, get_info, run_check, write_csv, water
from diagnostics import describe, finite

SAVED = HERE/'data'/'extra'
PLAN = [('P1i',3), ('P1u',5), ('P2i',2), ('P2u',6)]


def read_inputs():
    blocks = list(frames(stored(SAVED/'inputs.xyz')))
    source = rows(SAVED/'inputs.csv')
    require(len(source)==len(blocks)==14, 'source count')
    for k,(r,block) in enumerate(zip(source,blocks),1):
        digest = hashlib.sha256(block.encode('utf8')).hexdigest()
        require(r['sha256']==digest==r['normalized_sha256'] and int(r['id'])==k,
                'PR #297 input '+str(k))
        stage = 'round2' if k<=8 else 'round1'
        name = r['source']
        require(r['path']==('r2/' if k<=8 else '')+name+'.xyz', name)
        require(block.startswith('450\n'), name)
        yield name,stage,stored(SAVED/'inputs.xyz'),k,block
    runs = rows(SAVED/'runs.csv')
    require([(r['id'],int(r['input'])) for r in runs]==PLAN, 'selection')
    hops = rows(SAVED/'hops.csv')
    require(sum(int(r['rejected_hop']) for r in runs)==1184 and
            [sum(int(r[k]) for r in hops) for k in ('attempts','screened','accepted','records')]
            ==[120000,49928,34492,57],'P ledger')
    for index,r in enumerate(runs):
        tag = r['id']
        path = stored(SAVED/(tag+'.xyz'))
        raw, = frames(path)
        info = get_info(raw)
        require(info['model']=='tip4p' and info['seed']==r['seed']==str(22539+index)
                and info['proposal']==r['best_step'] and r['steps']=='30000'
                and r['temp']=='1.75' and r['rule']==('10' if tag.endswith('i') else '-9'),
                'run '+tag)
        yield tag,'continuation',path,1,raw


def replay(side, data, historical):
    dest = OUT/('extra-repeat-'+side)
    dest.mkdir(exist_ok=True,parents=True)
    srcfile = historical_program('hop') if historical else HERE/'hop.cpp'
    print('Historical fast-math, incomplete finite checks. Replay only.' if historical else
          'Ordinary floating point. The trajectory may differ from the archive.')
    exe = compile_program('hop-'+side,srcfile,historical)
    for run in rows(SAVED/'runs.csv'):
        name = run['id']
        if side!='all' and name[-1]!=side:
            continue
        src = dest/(name+'-input.xyz')
        src.write_text(data[int(run['input'])-1][-1],encoding='utf8')
        out = dest/(name+'.xyz')
        log = dest/(name+'.log')
        with log.open('w',encoding='utf8') as stream:
            subprocess.run([exe,'tip4p',src,out,run['rule'],run['seed'],run['steps'],
                            run['temp']],cwd=ROOT,check=True,stdout=stream)
        end = log.read_text(encoding='utf8').splitlines()[-1].split()
        print(name,'byte-identical',out.read_bytes()==(stored(SAVED/out.name)).read_bytes(),
              'CPU s',end[-1],flush=True)
        require(end[:-1]==['end',*(run[k] for k in
                ('steps','rejected_hop','restarts','exact_calls','near_calls'))],
                'different trajectory '+name)
        for p in (out,stored(SAVED/out.name)):
            (model,mols), = water.read(p)
            rep = water.report(mols,model)
            require(not rep['errors'] and rep['force']<.01, name)
            if p==out:
                fresh = rep
            else:
                require(abs(rep['energy']-fresh['energy'])<1e-5 and rep['core']==fresh['core'],
                        'different endpoint '+name)


def panels(key, extra):
    main = [dict(t,ref='m'+t['row']) for t in rows('data/energies.csv') if t['model']==key]
    new = [dict(t,ref='s'+t['row']) for t in extra if t['model']==key]
    old = [t for t in main if t['stage'] in ('old','recent')]
    require((len(main),len(new),len(old))==(86,18,27),'scope')
    full = main+new
    root = {}
    for r in rows('runs.csv'):
        start = r['start']
        for child in r['products'].split():
            root[child] = r['id'] if r['method']=='erode' else root.get(start,start)
    def omit(*cuts):
        return [r for r in full if root.get(r['source']) not in cuts]
    yield 'MBpair', [t for t in old if t['source'].startswith('b-mb-pol-')]
    yield 'R2AC', new[:8:2]
    yield 'R2BD', new[1:8:2]
    yield 'R1R2-T', new[:8]+new[12:14]
    yield 'PR297', new[:14]
    yield 'P1', new[14:16]
    yield 'P2', new[16:18]
    yield 'P', new[14:18]
    yield 'public', old+new[:14]
    yield 'main+297', main+new[:14]
    yield 'all', full
    yield 'omit-E1i', omit('E1i')
    yield 'omit-E2u', omit('E2u')
    yield 'omit-both', omit('E1i','E2u')
    yield 'omit-cuts', omit('E1i','E1u','E2i','E2u')


def rank(scope,field,limit):
    # Same tie convention as verify.pick, here applied to 7-decimal CSV energies.
    winners = [None,None]
    for t in scope:
        ix = int(int(t[field])>=limit)
        s = winners[ix]
        if s is None or Decimal(t['E']) < Decimal(s['E'])-Decimal('1e-6'):
            winners[ix] = t
    return winners


def pooled(folder):
    table = []
    extra = rows(folder/'energies.csv')
    for key in POTS:
        for name,pool in panels(key,extra):
            for field,limit in [('core',10),('core',15),('core',20),('core',22),
                                ('all4',10),('all4',15),('all4',20),('r34',10),('r36',10)]:
                u,i = rank(pool,field,limit)
                def cols(r):
                    return [r[v] for v in ('ref','source',field,'E')] if r else ['']*4
                gap = Decimal(i['E'])-Decimal(u['E']) if u and i else ''
                table.append([key,name,field,limit,len(pool),*cols(u),*cols(i),gap])
                if key=='T' and name in ('R2AC','R2BD') and field=='core' and limit==10:
                    a,b = (0,1) if name=='R2AC' else (2,3)
                    require([i['ref'],u['ref']]==['s'+str(PLAN[j][1]) for j in (a,b)],name)
    write_csv(folder/'compare.csv',
              'model pool field threshold n ref_u source_u core_u E_u ref_i source_i core_i E_i G',
              table)


def local_check(folder):
    from local import certificate, controls
    controls()
    start = time.process_time()
    table = []
    for idx,(code,block,r,prior) in enumerate(bound('s'),1):
        items,_ = certificate(block,r)
        table.append([idx,r['model'],r['source'],r['core'],*confirm(items,prior,code)])
        if idx%9==0:
            print('extra certificates',idx,flush=True)
    write_csv(folder/'local.csv','row model source core gradient_upper shift_upper '
              'row_sum_upper relaxation_upper table_error_upper',table)
    print('supplement certificate CPU seconds',time.process_time()-start,flush=True)


def bounds(folder, use_new=False):
    # Intervals [E - error, E + error] from the two local certificate tables.
    # Do not break near ties. Valid only for the certified default classification.
    errors = {}
    for tag,energies,certs in [('m',HERE/'data',HERE/'data'),
                               ('s',SAVED,folder if use_new else SAVED)]:
        a = [v for _,_,v,_ in bound(tag)]
        b = rows(certs/'local.csv')
        require(len(a)==len(b)==(258 if tag=='m' else 54),'certificate count')
        for t,r in zip(a,b):
            require(all(t[k]==r[k] for k in ('row','model','source','core')),r['row'])
            err = Decimal(r['table_error_upper'])
            require(0<err<Decimal('6e-8'),'bound')
            errors[tag+t['row']] = err
    result = []
    for key in POTS:
        for name,pool in panels(key,rows(SAVED/'energies.csv')):
            if name not in ('public','main+297','all'):
                continue
            def minimum(side,sign):
                return min(Decimal(t['E'])+sign*errors[t['ref']] for t in pool
                           if (int(t['core'])>=10)==side)
            u,v,i,j = [minimum(side,s) for side in (False,True) for s in (-1,1)]
            require((i-v>0 if name=='public' else j-u<0),name)
            result.append([key,name,len(pool),u,v,i,j,i-v,j-u])
    write_csv(folder/'bounds.csv','model pool n u_lo u_hi i_lo i_hi G_lo G_hi',result)


def compare_saved(folder, fresh):
    for filename in ('energies.csv','labels.csv','stability.csv','compare.csv','bounds.csv'):
        if not (folder/filename).exists():
            continue
        a,b = rows(folder/filename),rows(SAVED/filename)
        require(len(a)==len(b),filename)
        for x,y in zip(a,b):
            for k in x:
                if k in ('max_grad','max6_abs','max_fd_error','force','torque'):
                    finite(float(x[k]),float(y[k]))
                    continue
                if x[k] and k in ('E','G','E_u','E_i','LJ12','LJ6','Coulomb','lambda7'):
                    tol = 2e-7 if not fresh and k in ('LJ12','LJ6','Coulomb') else 2e-5
                    require(abs(float(x[k])-float(y[k]))<tol,(filename,k,x[k],y[k]))
                elif filename=='bounds.csv' and k.endswith(('_lo','_hi')):
                    require(abs(Decimal(x[k])-Decimal(y[k]))<Decimal('2e-7'), k)
                else:
                    require(x[k]==y[k],(filename,k,x[k],y[k]))


def evaluate_all(folder, data, fresh):
    archive = construct(folder,data) if fresh else stored(SAVED/'frames.xyz')
    records = evaluate(folder,data,archive)
    for r in records[14:18]:
        path = stored(SAVED/(r['name']+'.xyz'))
        (model,raw), = water.read(path)
        rep = water.report(raw,model)
        require(model=='tip4p' and not rep['errors'] and rep['force']<.01
                and abs(rep['energy']-r['e'])<1e-4 and rep['core']==r['core']
                and (r['core']>=10)==r['name'].endswith('i'),r['name'])
    write_csv(folder/'stability.csv',
              'row model source max6_abs lambda7 max_fd_error rings4 rings5 rings6 '
              'D2A2 D2A2_core r34 core r36 all4 largest_component',
              ([r['row'],r['model'],r['name'],*describe(r['mols'],POTS[r['model']])]
               for r in records))
    run_check([stored(SAVED/'inputs.xyz'),*(t[2] for t in data[14:]),archive], folder/'check.txt')
    pooled(folder)


def main():
    p = argparse.ArgumentParser()
    g = p.add_mutually_exclusive_group()
    g.add_argument('--relax',action='store_true',help='rebuild 18 x 3 supplementary minima')
    g.add_argument('--search',choices=('i','u','all'),help='repeat the selected searches only')
    g.add_argument('--local',action='store_true',help='certify all 54 saved supplementary minima')
    p.add_argument('--historical',action='store_true',
                   help='original fast P trajectory only, without current finite guards')
    args = p.parse_args()
    require(not args.historical or args.search, 'use --historical with --search only')
    data = list(read_inputs())
    if args.search:
        replay(args.search,data,args.historical)
        return
    folder = OUT/('extra-local' if args.local else 'extra-relax' if args.relax else 'extra')
    folder.mkdir(parents=True,exist_ok=True)
    if args.local:
        local_check(folder)
    else:
        evaluate_all(folder,data,args.relax)
        if not args.relax:
            require(logical_output(folder/'check.txt')==(SAVED/'check.txt').read_bytes(),
                    'water.py output')
    bounds(folder,args.local)
    compare_saved(folder,args.relax)
    print('supplement OK',folder.name)


if __name__=='__main__':
    main()
