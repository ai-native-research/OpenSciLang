#!/usr/bin/env python3
"""Optional comparisons with GavinNull's earlier, reviewed code.
SciPy and NumPy required. dainuofei, CC BY 4.0.
"""
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import argparse
import csv
import sys
from sources import stored, HERE, POTS, CROSS, require, rows, verify_tools

verify_tools()
import water
import numpy as np
from diagnostics import finite, core_at
from bindings import FOLDERS, population, bound

# Read the cited file before running. Keep the original implementation intact.
path = CROSS/'recheck.py'
require(sha256(path.read_bytes()).hexdigest()==
        'b24331ff0054eca71648185aa6b8dadefbb7ab2044fba45370fe55779b81550b',
        'reviewed recheck.py version required')
spec = spec_from_file_location('gavinnull_baseline',path)
reference = module_from_spec(spec)
spec.loader.exec_module(reference)
folder = HERE/'data'/'extra'


def compare_energy(m,model):
    # Match the topic's prefactors. Passing ke=0 separately isolates LJ,
    # linear in R for the two models tabulated with sigma and epsilon/k.
    e,f,t = reference.energy_forces(m,model,ke=water.COULOMB,full=True)
    if model!='tip4p':
        ratio = .00831446262/reference.R-1
        a,b,c = reference.energy_forces(m,model,ke=0.,full=True)
        e,f,t = e+ratio*a,f+ratio*b,t+ratio*c
    finite(e,f,t)
    return e,max(abs(f).max(),abs(t).max())


def labels(m,cut,nearest):
    kinds,adj = reference.chillplus(m,rc=cut,nearest4=nearest)
    lookup = {'hexagonal':'Ih','cubic':'Ic'}
    active = {i:lookup[k] for i,k in enumerate(kinds) if k in lookup}
    groups = []
    left = set(active)
    while left:
        component = {min(left)}
        old = set()
        while old!=component:
            old = component
            component = old | {j for i in old for j in adj[i] if j in active}
        groups.append(sorted(component))
        left -= component
    chosen = max(groups,key=len,default=[])
    tags = ' '.join(f'{i}:{v}' for i,v in active.items())
    return tags,' '.join(map(str,chosen)),len(chosen)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--later',action='store_true',help='check late and screening frames instead of m and s')
    args = p.parse_args()
    strict = {r['ref']:r for r in rows(folder/'strict.csv')}
    cut = {r['ref']:r for r in rows(folder/'nearby.csv')}
    require(len(strict)==312 and len(cut)==104,'table length')
    if args.later:
        strict = {r['ref']:r for r in rows('data/audit/strict.csv')}
        require(len(strict)==3*(population('l')+population('w')),'later table')
    writer = csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow('ref model E_abs_diff max_grad core all4 c3499 c3501'.split())
    for tag in ('lw' if args.later else 'ms'):
        d = FOLDERS[tag]
        bound(tag)
        energies = rows(d/'energies.csv')
        labels_saved = rows(d/'labels.csv')
        mols = list(water.read(stored(d/'frames.xyz')))
        require(len(energies)==len(mols)==len(labels_saved)==3*population(tag),tag)
        for e,r,(model,original) in zip(energies,labels_saved,mols):
            ref = tag+e['row']
            require(model==POTS[e['model']] and r['row']==e['row'],ref)
            m = np.array([water.rigid(v)[0] for v in original])
            val,g = compare_energy(m,model)
            diff = abs(val-float(e['E']))
            require(diff<5.2e-8 and g<1.1e-6,(ref,diff,g))
            if args.later:
                types,group = core_at(m,3.5,True)
                require(strict[ref]['ice_types']==' '.join(f'{i}:{x}' for i,x in enumerate(types) if x)
                        and strict[ref]['largest_component']==' '.join(map(str,group)),ref)
            for nearest,col,exp in [(True,'core',r),(False,'all4',strict[ref])]:
                kinds,group,n = labels(m,3.5,nearest)
                require(kinds==exp['ice_types'] and group==exp['largest_component']
                        and int(e[col])==n,ref+' '+col)
            out = ['','']
            if model=='tip4p' and not args.later:
                out = [labels(m,k/1000,False)[2] for k in (3499,3501)]
                require(out==[int(cut[ref]['c3499']),int(cut[ref]['c3501'])],ref)
            writer.writerow([ref,e['model'],f'{diff:.4g}',f'{g:.4g}',e['core'],e['all4'],*out])


if __name__=='__main__':
    main()
