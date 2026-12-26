"""Matched cycle diagnostics using fixed oxygen skeletons. CC BY 4.0."""
import subprocess
from sources import stored, ROOT, HERE, OUT, POTS, require, compile_program, frames
import water
import numpy as np
from diagnostics import finite


PAIRS = [('H2i','D1i-u'), ('H10i','D2i-u')]
DIRECTIONS = [(x,y) for a,b in PAIRS for x,y in [(a,b),(b,a)]]


def paired_test(folder, records, fresh):
    # The two geometries are related by a single graph reversal with no
    # change of molecule indexing. Keep the O coordinates and exchange
    # orientations. The orientation minimization never changes the O sites.
    items = {(r['model'],r['name']):r for r in records}
    scratch = OUT/'exchange'
    scratch.mkdir(exist_ok=True)
    if fresh:
        exe = compile_program('clamp',HERE/'clamp.cpp',False)
        path = folder/'exchange.xyz'
        with path.open('w', encoding='utf8') as f:
            for key in POTS:
                for x,y in DIRECTIONS:
                    a,b = [items[key,t] for t in (x,y)]
                    s1,s2 = scratch/'a.xyz',scratch/'b.xyz'
                    s1.write_text(a['raw'], encoding='utf8')
                    s2.write_text(b['raw'], encoding='utf8')
                    p,q = scratch/'fixed.xyz',scratch/'released.xyz'
                    subprocess.run([exe,POTS[key],s1,s2,p,q],cwd=ROOT,check=True,capture_output=True)
                    for r in (p,q):
                        block = r.read_text(encoding='utf8').splitlines()
                        block[1] += f' oxygen={x} orientation={y}'
                        f.write('\n'.join(block)+'\n')
    else:
        path = stored('data/exchange.xyz')
    strings = list(frames(path))
    data = list(water.read(path))
    require(len(strings)==len(data)==2*len(POTS)*len(DIRECTIONS),'exchange count')
    results = []
    k=0
    for key, model in POTS.items():
        for x,y in DIRECTIONS:
            a,b = [items[key,t] for t in (x,y)]
            for fixed in (True,False):
                actual, raw = data[k]
                block = strings[k]
                k+=1
                require(actual==model and f'oxygen={x} orientation={y}' in block, 'exchange order')
                m = [water.rigid(r)[0] for r in raw]
                energy,g = water.gradient(m,model)
                finite(energy, g, raw, m)
                g = np.abs(g).reshape(-1,6)
                force,torque = g[:,:3].max(),g[:,3:].max()
                ref = a if fixed else b
                same = set(water.bonds(m))==set(water.bonds(b['mols']))
                require(water.ice(m)==water.ice(ref['mols']), 'oxygen class')
                require(same and torque<2e-5, 'bond graph or torque')
                if fixed:
                    displacement = np.asarray(m)[:,0]-np.asarray(a['mols'])[:,0]
                    require(np.abs(displacement).max()<1e-10 and force>.01,'fixed O test')
                else:
                    require(abs(energy-b['e'])<1e-5 and force<1e-5,'release test')
                results.append([k,key,x,y,'fixed' if fixed else 'free',f'{energy:.7f}',
                                f"{energy-a['e']:.7f}",f'{force:.4g}',f'{torque:.4g}',
                                len(water.ice(m)[1])])
    return path, results
