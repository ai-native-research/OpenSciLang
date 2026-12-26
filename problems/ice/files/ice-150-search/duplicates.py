#!/usr/bin/env python3
"""Late check of all 150-water XYZ in Ephemeral6's recheck. No third-party scripts.
New relaxed coordinates are regenerated in .cache. dainuofei, CC BY 4.0.
"""
import argparse
import time
from hashlib import sha256
from pathlib import Path
import os
from bindings import bound, confirm, FOLDERS
from sources import stored, HERE, FILES, POTS, OUT, frames, rows, require
from verify import construct, evaluate, run_check, write_csv, water
from diagnostics import finite, core_at
import numpy as np

NAME = '20261226-161604-ephemeral6-a5b6'
ROOT = Path(os.environ.get('ICE150_RECHECK_DIR',FILES/NAME)).resolve()
DEST = OUT/'late'


def candidates():
    for p in sorted(ROOT.rglob('*.xyz')):
        for k,block in enumerate(frames(p),1):
            if int(block.splitlines()[0])==450:
                yield p.parent.name+'-'+p.stem,'late',p,k,block


def compare(x,y):
    # Keep the O numbering fixed. Use a proper rotation, allow independent
    # permutations of the two equivalent hydrogens within each molecule.
    x = np.array(x)
    y = np.array(y)
    finite(x,y)
    x -= x[:,0].mean(axis=0)
    y -= y[:,0].mean(axis=0)
    u,_,v = np.linalg.svd(x[:,0].T@y[:,0])
    finite(u,_,v,np.linalg.det(u@v))
    if np.linalg.det(u@v)<0:
        u[:,-1] *= -1
    x = x@(u@v)
    def distances(z):
        return np.linalg.norm(z[:,None,0]-z[None,:,0],axis=2)
    def hdiff(a,b):
        return np.linalg.norm(a-b,axis=2).max(axis=1)
    h = np.minimum(hdiff(x[:,1:],y[:,1:]),hdiff(x[:,1:],y[:,2:0:-1]))
    delta = abs(distances(x)-distances(y))
    oxy = np.linalg.norm(x[:,0]-y[:,0],axis=1)
    finite(delta,oxy,h)
    return delta.max(),oxy.max(),h.max()


def known():
    for prefix,d,n,count in [('m',HERE/'data',86,27),('s',HERE/'data'/'extra',18,14)]:
        for k,((model,m),r) in enumerate(zip(water.read(stored(d/'frames.xyz')),rows(d/'energies.csv'))):
            if k%n<count:
                yield model,m,r,prefix+r['row']


def match(records,inputs):
    refs = list(known())
    require(len(refs)==123,'public references')
    for r,(_,_,path,k,block) in zip(records,inputs*3):
        key = r['model']
        model = POTS[key]
        x = r['mols']
        matches = []
        for name,y,s,label in refs:
            if name!=model or abs(r['e']-float(s['E']))>1e-5:
                continue
            d,o,h = compare(x,y)
            if max(d,o,h)>1e-5:
                continue
            if (water.ice(x)!=water.ice(y) or sorted(water.bonds(x))!=sorted(water.bonds(y))
                or core_at(x,3.5,True)!=core_at(y,3.5,True)):
                continue
            err = abs(r['e']-water.report(y,model)['energy'])
            require(err<1e-6,label)
            matches.append((max(d,o,h),label,err,d,o,h))
        require(matches,(r['row'],key,r['name'],'no match'))
        _,ref,err,d,o,h = min(matches)
        yield [r['row'],key,path.relative_to(ROOT).as_posix(),k,
               sha256(block.encode('utf8')).hexdigest(),ref,r['core'],r['all4'],
               *(f'{v:.4g}' for v in (d,o,h))]



def enclose(matches):
    """Enclose the 42 regenerated minima, compare to the matched representatives."""
    from decimal import Decimal
    from local import certificate,controls
    from certify import frames as parse
    from strict import verify_frame, B
    from sources import frames as split
    controls()
    points = list(split(DEST/'frames.xyz'))
    data = rows(DEST/'energies.csv')
    ref = {name:r for tag in 'ms' for name,_,r,_ in bound(tag)}
    original = bound('l')
    public = rows('data/extra/limits.csv')
    table = []
    require(len(points)==len(matches)==len(data)==42,'duplicate checks')
    for index,(block,row,target) in enumerate(zip(points,data,matches),1):
        (_,atoms), = parse(block)
        _,_,group,_ = verify_frame(atoms,B('1e-6'))
        require(len(group)==int(row['all4']),row['source'])
        quantities,_ = certificate(block,row)
        code,saved,entry,prior = original[index-1]
        require(saved==block and target[5]==prior['ref'] and
                all(row[k]==entry[k] for k in ('row','model','source','core','all4','E')),
                code+' changed on regeneration, use prove.py --sets l for the archive')
        fields = confirm(quantities,prior,code)
        low = Decimal(row['E'])-Decimal(fields[-1])
        high = Decimal(row['E'])+Decimal(fields[-1])
        selected = ref[target[5]]
        require(row['model']==selected['model'] and
                row['core']==selected['core'] and row['all4']==selected['all4'],
                'matched reference')
        require(max(abs(v-Decimal(selected['E'])) for v in (low,high))<Decimal('3e-7'),
                'reference interval')
        # Strictly above the incumbent of its own class and model. This also
        # excludes each new frame at the default threshold in the full pool.
        key = 'i_hi' if int(row['core'])>=10 else 'u_hi'
        current, = [r for r in public if r['pool']=='public' and r['model']==row['model']
                    and r['field']=='core' and r['threshold']=='10']
        require(low>Decimal(current[key]),'late input could improve')
        table.append([index,row['model'],target[5],*fields])
        if index%7==0:
            print('additional certificates',index,flush=True)
    write_csv(DEST/'duplicate-bounds.csv','row model ref gradient_upper shift_upper '
              'row_sum_upper relaxation_upper table_error_upper',table)


def run():
    parser = argparse.ArgumentParser()
    parser.add_argument('--local',action='store_true',help='also bound the 42 regenerated minima')
    args = parser.parse_args()
    data = list(candidates())
    require(len(data)==14,'missing Ephemeral6 inputs at '+str(ROOT))
    DEST.mkdir(exist_ok=True,parents=True)
    path = construct(DEST,data)
    records = evaluate(DEST,data,path)
    run_check([path],DEST/'check.txt')
    saved = stored(FOLDERS['l']/'frames.xyz')
    identical = path.read_bytes()==saved.read_bytes()
    print('late XYZ byte-identical',identical)
    if identical:
        require((DEST/'check.txt').read_bytes()==(FOLDERS['l']/'check.txt').read_bytes(),
                'late stock output')
        require((DEST/'labels.csv').read_bytes()==(FOLDERS['l']/'labels.csv').read_bytes(),
                'late labels')
    pairs = list(match(records,data))
    cols = 'row model input frame sha256_lf ref core all4 max_dOO max_O max_H'
    write_csv(DEST/'duplicates.csv',cols,pairs)
    print('matches',len(pairs),'maxima',*(max(float(t[k]) for t in pairs) for k in (-3,-2,-1)))
    for key in POTS:
        for ice in (False,True):
            sample = [r['e'] for r in records if r['model']==key and (r['core']>=10)==ice]
            current, = [r for r in rows('data/extra/compare.csv') if r['model']==key
                        and r['pool']=='public' and r['field']=='core' and r['threshold']=='10']
            require(min(sample)>float(current['E_i' if ice else 'E_u'])+.001,'new lower energy')
    if (HERE/'data'/'extra'/'duplicates.csv').is_file():
        old_rows = rows('data/extra/duplicates.csv')
        require(len(old_rows)==len(pairs),'late frames')
        for row,old in zip(pairs,old_rows):
            require(all(str(v)==old[k] for v,k in zip(row[:5],cols.split())),row)
            require(str(row[6])==old['core'] and str(row[7])==old['all4'],row)
    if args.local:
        start = time.process_time()
        enclose(pairs)
        print('extra local CPU seconds',time.process_time()-start)
    print('all 42 redundant by geometry and energy, both classes unchanged')


if __name__=='__main__':
    run()
