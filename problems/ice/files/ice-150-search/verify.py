#!/usr/bin/env python3
"""Recompute the energy, class, competition and curvature checks. CC BY 4.0."""
import argparse
import csv
import subprocess
import sys
import time
import math
import hashlib
from sources import (stored, raw_path, raw_paths, HERE, OUT, ROOT, cut_source, POTS, BASE, compile_program, verify_tools,
                     frames, inventory, require, rows, relative)

verify_tools()
import water
from lineages import summarize
from network import check_sweeps, joint_table, components, test_moves
from crossover import paired_test, DIRECTIONS
from diagnostics import finite, core_at, describe, pair_terms, test_controls


def write_csv(path, columns, table):
    with path.open('w', encoding='utf8', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(columns.split())
        writer.writerows(table)


def run_check(paths, dest, partial=0):
    args = [str(p.relative_to(ROOT)) for p in paths]
    check = subprocess.run([sys.executable, 'problems/ice/tools/water.py', 'check', *args],
                           cwd=ROOT, check=True, capture_output=True, text=True)
    require(check.stdout.count('not relaxed')==partial and 'NOT VALID' not in check.stdout, 'check')
    dest.write_text(check.stdout, encoding='utf8')


def logical_output(path):
    # Compare exactly apart from the prefix of restored coordinate paths.
    actual = (OUT/'unpacked').relative_to(ROOT).as_posix().encode('utf8') + b'/'
    logical = HERE.relative_to(ROOT).as_posix().encode('utf8') + b'/'
    return path.read_bytes().replace(actual,logical)


def construct(folder, inputs):
    exe = compile_program('polish', HERE / 'polish.cpp', False)
    output = folder / 'frames.xyz'
    cache = OUT / 'single.xyz'
    tmp = OUT / 'input.xyz'
    calls = 0
    with output.open('w', encoding='utf8') as f:
        for key, model in POTS.items():
            for name, _, path, k, raw in inputs:
                tmp.write_text(raw, encoding='utf8')
                result = subprocess.run([exe, model, tmp, cache], cwd=ROOT, check=True,
                                        capture_output=True, text=True)
                a, g, c, n, _ = result.stdout.split()
                finite(float(a), float(g))
                require(0<=float(g)<5e-6, name)
                calls += int(n)
                block = cache.read_text(encoding='utf8').splitlines()
                block[1] += f' source={name} core={c}'
                f.write('\n'.join(block)+'\n')
    print('polish full gradient calls', calls)
    return output


def get_info(block):
    return dict(word.split('=', 1) for word in block.splitlines()[1].split() if '=' in word)


def evaluate(folder, inputs, archive):
    cases = [(key, model, origin) for key, model in POTS.items() for origin in inputs]
    strings = list(frames(archive))
    molecules = list(water.read(archive))
    require(len(strings)==len(cases)==len(molecules), 'archive size')
    csv_rows = []
    summary = []
    records = []
    for row, ((key, model, (name, stage, _, _, _)), block, (actual, start)) in enumerate(
            zip(cases, strings, molecules), 1):
        tag = get_info(block)
        require(tag['source']==name and actual==model and len(start)==150, name)
        finite(start)
        rigid = [water.rigid(m) for m in start]
        finite([q[1] for q in rigid])
        require(max(q[1] for q in rigid)<1e-9, f'shape {row}')
        mols = [q[0] for q in rigid]
        rep = water.report(start, model)
        e, g, c = rep['energy'], rep['force'], rep['core']
        finite(e, g, *water.gradient(mols,model))
        require(not rep['errors'] and int(tag['core'])==c and g < 6e-6, f'{row} {rep}')
        require(abs(e-float(tag['E']))<2e-6, f'polish vs water: {row}')
        terms = pair_terms(mols, model, second=False)
        require(abs(e-sum(terms))<1e-6, f'electrostatics {row}')
        kinds, core = water.ice(mols)
        require(core_at(mols)==(kinds,core), f'core {row}')
        alt = [len(core_at(mols, d, strict)[1]) for d, strict in
               [(3.4, False), (3.6, False), (3.5, True)]]
        csv_rows.append([row,key,name,stage,f'{e:.7f}',f'{g:.3g}',rep['bonds'],
                         rep['Ih'],rep['Ic'],c,*alt,*(f'{v:.7f}' for v in terms)])
        groups = components(mols,kinds)
        require((groups[0] if groups else [])==core, f'group {row}')
        summary.append([row,name,' '.join(f'{i}:{x}' for i,x in enumerate(kinds) if x),
                        ' '.join(map(str,core)), ' '.join(str(len(v)) for v in groups)])
        records.append(dict(row=row, model=key, name=name, stage=stage,
                            e=e, core=c, r34=alt[0], r36=alt[1], all4=alt[2], raw=block,
                            mols=mols))
    write_csv(folder/'energies.csv',
              'row model source stage E max_grad bonds Ih Ic core r34 r36 all4 LJ12 LJ6 Coulomb', csv_rows)
    write_csv(folder/'labels.csv', 'row source ice_types largest_component component_sizes', summary)
    return records


def pick(group, threshold=10, field='core'):
    best = [None, None]
    for r in group:
        k = int(r[field]>=threshold)
        if best[k] is None or r['e'] < best[k]['e']-1e-6:
            best[k] = r
    return best


def comparison(folder, records):
    table = []
    core_table = []
    winners = {}
    stages = list(dict.fromkeys(r['stage'] for r in records))
    for key, model in POTS.items():
        universe = [r for r in records if r['model']==key]
        def pair(label, scope, threshold, field, data):
            u, i = pick(scope,threshold,field)
            def columns(r):
                if r is None:
                    return ['']*4
                return [r['row'],r['name'],r[field],f"{r['e']:.7f}"]
            delta = f"{i['e']-u['e']:.6f}" if u and i else ''
            data.append([key,label,field,threshold,len(scope),
                         *columns(u),*columns(i),delta])
            return u, i
        for index, stage in enumerate(stages):
            subset = [r for r in universe if r['stage'] in stages[:index+1]]
            u, i = pair(stage,subset,10,'core',table)
            require(u and i, stage)
            print(key, stage, u['name'], i['name'], f"G={i['e']-u['e']:+.5f}", flush=True)
        winners[key] = u,i
        for threshold in range(1, 25):
            pair('all',universe,threshold,'core',core_table)
        for field in ('r34','r36','all4'):
            pair('all',universe,10,field,core_table)
        pair('le5-or-ge16',[r for r in universe if r['core']<=5 or r['core']>=16],
             10,'core',core_table)
        agreement = [r for r in universe if all((r[f]>=10)==(r['core']>=10)
                     for f in ('r34','r36','all4'))]
        pair('agree',agreement,10,'core',core_table)
        for letter,r in zip('ui',(u,i)):
            (folder / f'{model}-n150-{letter}.xyz').write_text(r['raw'],encoding='utf8')
    cols = 'model through field threshold count row_u source_u core_u E_u row_i source_i core_i E_i G'
    write_csv(folder/'gaps.csv', cols, table)
    write_csv(folder/'sensitivity.csv', cols, core_table)
    info = []
    for r in records:
        key = r['model']
        info.append([r['row'],key,r['name'], *describe(r['mols'], POTS[key])])
        if r['row']%25==0:
            print('second derivative checks',r['row'],flush=True)
    write_csv(folder/'stability.csv',
              'row model source max6_abs lambda7 max_fd_error rings4 rings5 rings6 '
              'D2A2 D2A2_core r34 core r36 all4 largest_component', info)
    for key, (u,i) in winners.items():
        test_controls(i['mols'], POTS[key])


def fixed_checks(where):
    """Run the unmodified checker on the early pair and final TIP4P winners."""
    check = []
    files = [raw_path(n) for n in ('H5u','H7i')]
    files += [where/f'tip4p-n150-{label}.xyz' for label in 'ui']
    for key, model in POTS.items():
        cmd = ['problems/ice/tools/water.py','check','--model',model,
               *(str(p.relative_to(ROOT)) for p in files)]
        out = subprocess.run([sys.executable, *cmd], cwd=ROOT, check=True,
                             capture_output=True, text=True)
        require('NOT VALID' not in out.stdout and
                out.stdout.count('not relaxed')==(0 if key=='T' else 4), 'fixed coordinates')
        check.append('python3 '+' '.join(cmd)+'\n'+out.stdout)
    return ''.join(check)


def confirm_endpoint(model,raw,ref,tag):
    """Compare energy, forces, labels, directed bonds and all O-O distances."""
    tmp = OUT/'confirmed.xyz'
    subprocess.run([OUT/'polish',model,raw,tmp],cwd=ROOT,check=True,capture_output=True)
    (got,m), = water.read(tmp)
    rep = water.report(m,model)
    b = ref['mols']
    require(got==model and not rep['errors'] and rep['force']<6e-6 and
            abs(rep['energy']-ref['e'])<1e-5 and water.ice(m)==water.ice(b)
            and sorted(water.bonds(m))==sorted(water.bonds(b)),(model,tag))
    deviation = max(abs(math.dist(m[i][0],m[j][0])-math.dist(b[i][0],b[j][0]))
                    for i in range(len(m)) for j in range(i))
    require(deviation<1e-4,(model,tag,deviation))
    print('confirm',model,tag,'max O-O distance difference',f'{deviation:.3g}',flush=True)


def parents(folder, fresh):
    """Recheck the 175-water TIP4P screen for the four actual cut sources."""
    packed_parents = stored('data/parents.xyz')
    data = list(water.read(packed_parents))
    texts = list(frames(packed_parents))
    starts = [run for run in rows('runs.csv') if run['method']=='erode']
    require(len(texts)==len(data)==len(starts)==4, 'parent count')
    energies = []
    for tag, (model, p), block in zip(starts, data, texts):
        path = cut_source(tag['start'])
        meta = get_info(block)
        report = water.report(p, model)
        require(meta['input']==relative(path).as_posix() and meta['frame']=='1',
                'cut source')
        require(model=='tip4p' and len(p)==175 and not report['errors'] and
                abs(report['energy']-float(meta['E']))<2e-6 and report['force']<6e-6
                and (report['core']>=10)==tag['id'].endswith('i'), tag)
        energies.append(report['energy'])
        if fresh:
            ref = {'mols': p, 'e': report['energy']}
            confirm_endpoint(model, path, ref, tag['id']+' before cut')
    run_check([packed_parents], folder/'parents-check.txt')
    require(logical_output(folder/'parents-check.txt')==
            (HERE/'data'/'parents-check.txt').read_bytes(), 'parent report')
    print('pre-cut pairs (i,u) TIP4P gaps', energies[0]-energies[1], energies[2]-energies[3])


def parameters(folder, records, fresh):
    """Separate single-point parameter changes from structural relaxation.
    This is a paired control. It does not optimize over a continuous domain.
    """
    lookup = {(r['model'],r['name']):r for r in records}
    table = []
    reference = []
    for name in ('H5u','H7i'):
        (_, raw), = water.read(raw_path(name))
        reference.append([water.rigid(m)[0] for m in raw])
    final_t = pick([r for r in records if r['model']=='T'])
    fixed_t = [r['mols'] for r in final_t]
    for key, model in POTS.items():
        anchor = [lookup[key,n] for n in ('H5u','H7i')]
        same_sources = [lookup[key,r['name']] for r in final_t]
        if fresh and key!='T':
            for side, ref in zip('ui',same_sources):
                raw = folder/f'tip4p-n150-{side}.xyz'
                confirm_endpoint(model,raw,ref,'from final T '+side)
        winners = pick([r for r in records if r['model']==key])
        cases = [('fixed',anchor,reference),('relaxed',anchor,None),
                 ('final_T_fixed',final_t,fixed_t),('final_T_relaxed',same_sources,None),
                 ('all',winners,None)]
        for tag, pair, frozen in cases:
            mols = frozen if frozen is not None else [r['mols'] for r in pair]
            a,b = [pair_terms(m,model,second=False) for m in mols]
            u,i = [water.report(m, model) for m in mols]
            require(not u['errors'] and not i['errors'] and
                    abs(sum(a)-u['energy'])<1e-6 and abs(sum(b)-i['energy'])<1e-6,tag)
            table.append([key,tag,pair[0]['name'],pair[1]['name'],u['core'],i['core'],
                          *(f'{x:.7f}' for x in [u['energy'],i['energy'],*(b-a),sum(b-a)])])
    write_csv(folder/'parts.csv',
              'model variant source_u source_i core_u core_i E_u E_i LJ12 LJ6 Coulomb G',table)
    (folder/'fixed-check.txt').write_text(fixed_checks(folder if fresh else HERE),encoding='utf8')


def provenance(folder, inputs):
    seen = set()
    table = []
    for name, stage, path, frame, raw in inputs:
        require(name not in seen and raw.startswith('450\n'), name)
        seen.add(name)
        table.append([name,stage,relative(path).as_posix(),frame,
                      hashlib.sha256(raw.encode('utf8')).hexdigest()])
    for run in rows('runs.csv'):
        if run['method']=='erode':
            path = cut_source(run['start'])
            raw, = frames(path)
            require(raw.startswith('525\n'),run['start'])
            table.append([run['start'],'before_cut',relative(path).as_posix(),1,
                          hashlib.sha256(raw.encode('utf8')).hexdigest()])
    write_csv(folder/'inputs.csv', 'source stage path frame sha256', table)


def check_runs(records):
    """Cross-check the search ledger, input order, seeds and raw endpoints."""
    work = {r['id']: r for r in rows('data/work.csv')}
    hops = rows('data/hops.csv')
    plan = rows('runs.csv')
    require(len(set(r['id'] for r in plan))==len(plan), 'duplicate run')
    require(set(work)=={r['id'] for r in plan if r['method']!='stock'},'work list')
    require(set(r['id'] for r in hops)=={r['id'] for r in plan if r['method']=='hop'},'hops list')
    relaxed = {(r['model'],r['name']):r for r in records}
    catalog = {r['name'] for r in records if r['stage'] in ('old','recent')}
    summary = {'i':0.,'u':0.}
    require(sum(int(r['rejected_hop'] or 0) for r in work.values())==4459 and
            [sum(int(r[k] or 0) for r in work.values()) for k in
             ('refined_cuts','kept_cuts')]==[24,24],'rejection ledger')
    require([sum(int(r[k]) for r in hops) for k in ('attempts','screened','accepted','records')]
            ==[1213000,538452,394467,392],'hop summary')
    counts = {'i':0,'u':0}
    products = set()
    for run in plan:
        name, method, key = run['id'],run['method'],run['model']
        require(name[-1] in summary and float(run['cpu_s'])>0, name)
        summary[name[-1]] += float(run['cpu_s'])
        if method!='erode':
            require(run['start'] in catalog, 'nonexistent or later start '+name)
        if method=='sweep':
            trials = rows('data/'+name+'.csv')
            require(len(trials)==int(work[name]['n']) and int(work[name]['failed_sweep'])==0,name)
        else:
            n = int(run['steps_or_bound'])
            require(0<=int(run['best_step'])<=n,name)
            if method!='stock':
                require(int(work[name]['n'])==n, name)
            if method=='erode':
                w = work[name]
                require(0<int(w['kept_cuts'])<=int(w['refined_cuts'])<=n,name)
            if method=='hop':
                counts[name[-1]] += n
                stats = [r for r in hops if r['id']==name]
                require([int(r['move']) for r in stats]==list(range(6)) and
                        sum(int(r['attempts']) for r in stats)==n, name)
                for r in stats:
                    require(0<=int(r['records'])<=int(r['accepted'])<=int(r['screened'])
                            <=int(r['attempts']), name)
        for target in run['products'].split():
            require(target not in catalog, target)
            catalog.add(target)
            products.add(target)
            path = raw_path(target)
            (model, m), = water.read(path)
            info = get_info(path.read_text(encoding='utf8'))
            ref = water.report(m,model)
            end = relaxed[key,target]
            require(model==POTS[key] and len(m)==150 and not ref['errors'] and ref['force']<.01,
                    target+' start geometry')
            require(abs(ref['energy']-float(info['E']))<2e-5 and
                    abs(ref['energy']-end['e'])<1e-4 and ref['core']==end['core'], target+' raw')
            if method!='sweep':
                rule = int(run['rule'])
                require(info['seed']==run['seed'] and
                        (ref['core']>=rule if rule>0 else ref['core']<=-rule),target+' rule')
                if method in ('hop','erode'):
                    field = 'proposal' if method=='hop' else 'cut'
                    require(info[field]==run['best_step'],target+' step')
    require(products=={p.stem for p in raw_paths()},'unexpected raw file')
    print('search CPU seconds (i,u)',summary,'hop attempts',counts,flush=True)


def check_saved(folder, fresh):
    published = HERE/'data'
    require((published/'energies.csv').is_file(), 'missing reference table')
    for name in ('inputs.csv','labels.csv','energies.csv','gaps.csv','lineages.csv','sensitivity.csv','stability.csv','exchange.csv','parts.csv','joint.csv'):
        current = rows(folder/name)
        prior = rows(published/name)
        require(len(current)==len(prior), name)
        for index, (a,b) in enumerate(zip(current, prior), 1):
            for field in a:
                if field in ('max_grad','max6_abs','max_fd_error','force','torque'):
                    finite(float(a[field]),float(b[field]))
                    continue  # independently thresholded
                if field in ('LJ12','LJ6','Coulomb','lambda7','G','E','E_u','E_i','cost','excess') and a[field]:
                    tol = 2e-7 if not fresh and field in ('LJ12','LJ6','Coulomb') else 2e-5
                    require(abs(float(a[field])-float(b[field]))<tol, (name,index,field))
                else:
                    require(a[field]==b[field], (name,index,field,a[field],b[field]))
    if not fresh:
        for src in folder.glob('*-n150-?.xyz'):
            require(src.read_bytes()==(HERE/src.name).read_bytes(), src.name)
        for name in ('check.txt','fixed-check.txt'):
            # Archived water.py output predates lossless packing.
            require(logical_output(folder/name)==(published/name).read_bytes(),
                    'stock checks differ: '+name)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--relax', action='store_true', help='recreate every local relaxation')
    a = ap.parse_args()
    start = time.monotonic()
    folder = OUT/('fresh' if a.relax else 'saved')
    folder.mkdir(exist_ok=True,parents=True)
    inputs = list(inventory())
    provenance(folder, inputs)
    archive = construct(folder,inputs) if a.relax else stored('data/frames.xyz')
    records = evaluate(folder,inputs,archive)
    check_runs(records)
    comparison(folder,records)
    with (folder/'lineages.csv').open('w',encoding='utf8',newline='') as dest:
        summarize(folder/'energies.csv',dest)
    parents(folder,a.relax)
    parameters(folder,records,a.relax)
    check_sweeps(records)
    write_csv(folder/'joint.csv','case model row source core graph_match cost excess',
              joint_table(records))
    if a.relax:
        test_moves(records,confirm_endpoint,OUT/'reconstructed.xyz')
    exchange, table = paired_test(folder, records, a.relax)
    write_csv(folder/'exchange.csv','frame model oxygen orientation mode E cost force torque core',table)
    win_dir = folder if a.relax else HERE
    paths = [archive, *sorted(win_dir.glob('*-n150-?.xyz'))]
    require(len(paths)==7, 'missing winners')
    paths.extend(raw_paths())
    n20 = HERE/'data'/'n20.xyz'
    require((BASE/'n20.xyz').read_bytes()==n20.read_bytes(),'control origin')
    (_, small), = water.read(n20)
    control = water.report(small,'tip4p')
    require(abs(control['energy']+872.98875)<0.0001, 'n20 energy')
    print('n20 TIP4P',f"{control['energy']:.7f}")
    run_check(paths+[n20,exchange], folder/'check.txt',partial=len(POTS)*len(DIRECTIONS))
    check_saved(folder,a.relax)
    print('verified', len(records),'endpoints in',round(time.monotonic()-start,2),'s')


if __name__ == '__main__':
    main()
