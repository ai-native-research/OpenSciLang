#!/usr/bin/env python3
"""Positive controls using Ephemeral6's greedy logs and hflip.py (#377).
Reconstruct candidates for accepted steps, not the optimisation of rejected steps.
Read the linked source before use. dainuofei, CC BY 4.0.
"""
import json
import subprocess
import numpy as np
from branches import UP, SAVED, load_reference
from sources import OUT, ROOT, HERE, FILES, BASE, require, rows, verify_tools, compile_program
from trials import save
import water

R297 = FILES/'20261226-115759-gavinnull-f546'
DEST = OUT/'accepted'


def cases():
    for n,seed in ((90,7),(140,7),(160,7),(160,8)):
        for side in ('ice','noice'):
            key = f'tip4p-n{n}-{side}'
            suffix = '-seed8' if seed==8 else ''
            if n==90:
                origin = BASE/('tip4p-n90'+('-ice' if side=='ice' else '')+'.xyz')
            elif n==140:
                origin = R297/'r2'/('n140-'+side+('-B' if side=='ice' else '-D')+'-s2.xyz')
            else:
                origin = R297/(key+'.xyz')
            goal = origin if n==90 and side=='noice' else UP/(key+suffix+'.xyz')
            log = UP/'logs'/('greedy-g'+('8' if seed==8 else '')+'-'+key+'.json')
            yield n,seed,side,origin,goal,log


def polish(exe,h,m):
    f,g = DEST/'input.xyz',DEST/'output.xyz'
    # Use the author's XYZ writer for the trial, keeping its ten decimal places.
    h.write(f,m,'model=tip4p')
    fields = subprocess.check_output([exe,'tip4p',f,g],cwd=ROOT,text=True).split()
    model,geometry = h.read(g)
    energy = float(fields[0])
    require(model=='tip4p' and np.isfinite(geometry).all() and np.isfinite(energy)
            and 0<=float(fields[1])<5e-6,'polish')
    return energy,geometry


def run(exe,h,case):
    n,seed,side,start,goal,log = case
    print(n,seed,side,flush=True)
    archive = json.loads(log.read_text())
    require(archive['file']==start.name and archive['model']=='tip4p','origin')
    rng = np.random.default_rng(seed)
    e,m = polish(exe,h,h.rigid(h.read(start)[1]))
    require(abs(e-archive['E_start_relaxed'])<1e-4 and len(m)==n,start)
    near = h.neighbours_of(m)
    acc,free = h.assign(m),h.free_dirs(m)
    accepted = []
    total = 0
    for j,row in enumerate(archive['rounds']):
        require(j==row['round'] and row['accepted']==(row['gain']<-1e-3),log)
        same = []
        # Greedy draws 10 valid moves even if none is accepted. Its relax()
        # consumes no random numbers. Only recover trials of the logged type
        # and size in rounds which the archive says were accepted.
        attempts = 0
        for k in range(10):
            while True:
                attempts += 1
                require(attempts<10000,'walker stalled')
                proposal = h.random_flip(m,acc,free,rng,near)
                if proposal is not None and h.check_rules(proposal[0]):
                    break
            assignment,orientation,desc,p = proposal
            if not row['accepted'] or list(desc)!=row['move']:
                continue
            proposal_energy,new = polish(exe,h,h.build(m,assignment,orientation,p))
            total += 1
            if abs(proposal_energy-row['best_try_E'])<1e-4:
                # In the reference log a chain's size counts vertices.
                path = [int(i) for i in p]
                if desc[0]=='chain':
                    path.reverse()
                    end = path[-1]
                    where, = np.flatnonzero(acc[end]!=assignment[end])
                    code = 'P-'+ '-'.join(map(str,path))+'.'+str(where)
                else:
                    index = path.index(min(path))
                    path = path[index:]+path[:index]
                    code = 'C-'+'-'.join(map(str,path))
                contact = len(set(water.ice(m.tolist())[1])&set(path))
                same.append((k,code,proposal_energy,new,contact))
        if row['accepted']:
            require(same and len({s[1] for s in same})==1,(log.name,j,[q[:2] for q in same]))
            k,code,x,endpoint,contact = same[0]
            require(x<e-.001 and abs((x-e)-row['gain'])<1e-4,(log.name,j,'gain'))
            accepted.append([n,seed,side,j,len(same),k,code,contact])
            e,m = x,endpoint
            acc,free = h.assign(m),h.free_dirs(m)
    require(abs(e-archive['E_final'])<1e-4,goal)
    model,reference = h.read(goal)
    require(model=='tip4p' and h.check_rules(h.assign(reference)),goal)
    scale = lambda x:np.linalg.norm(x[:,None]-x,axis=-1)
    error = float(np.max(np.abs(scale(m[:,0])-scale(reference[:,0]))))
    require(error<1e-3 and water.ice(m.tolist())==water.ice(reference.tolist()) and
            np.array_equal(h.assign(m),h.assign(reference)),(log.name,error))
    print('rounds',len(archive['rounds']),'accepted',len(accepted),'screened by descriptor',total,
          'max O-O difference',error,flush=True)
    return accepted


def recover():
    verify_tools()
    DEST.mkdir(exist_ok=True,parents=True)
    exe = compile_program('accepted-test',HERE/'polish.cpp')
    h = load_reference()
    data = []
    for case in cases():
        data.extend(run(exe,h,case))
    save(DEST/'accepted.csv','n seed side round occurrences first_try code core_intersection',data)
    return data


if __name__=='__main__':
    recover()
    require(rows(DEST/'accepted.csv')==rows(SAVED/'accepted.csv'),'different accepted proposals')
