#!/usr/bin/env python3
"""Rank saved XYZ frames with the topic checker. No third-party modules.
Frame order, not labels, defines the public set. dainuofei, CC BY 4.0.
"""
import argparse
import math
from pathlib import Path
from sources import OUT, stored, verify_tools
verify_tools()
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'tools'))
import water

MODELS = ('tip4p','tip4p-2005','tip4p-ice')


def recompute(late, fresh=False, updated=False):
    archives = [('m',HERE/'data',86,27), ('s',HERE/'data'/'extra',18,14)]
    if late:
        folder = OUT/'late' if fresh else HERE/'data'/'late'
        archives.append(('l',folder,14,14))
    if updated:
        data = HERE/'data'
        # Each model's last Z frame is the one-arm mechanism control.
        archives.extend([('w',data/'audit',11,0),('f',data/'recent',6,6),
                         ('z',data/'branches'/'gains',6,0)])
        extra = data/'branches'/'follow'/'gains'
        archives.append(('y',extra,3,0))
    for code,d,n,old in archives:
        path = d/'frames.xyz' if code=='l' and fresh else stored(d/'frames.xyz')
        count = 0
        for i,(model,molecules) in enumerate(water.read(path)):
            count += 1
            ref = code+str(count)
            if i>=3*n or model!=MODELS[i//n] or len(molecules)!=150:
                raise ValueError('model, molecule count or frame order at '+ref)
            if any(not math.isfinite(x) for mol in molecules for atom in mol for x in atom):
                raise ValueError('non-finite coordinate at '+ref)
            r = water.report(molecules,model)
            if r['errors'] or not (r['force']<6e-6 and abs(r['energy'])<float('inf')):
                raise ValueError((ref,r))
            if code!='z' or i%n<n-1:
                yield model,i%n<old,r['energy'],r['core'],ref
        if count!=3*n:
            raise ValueError('incomplete input '+str(path))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--threshold', type=int, default=10, help='connected Ih/Ic molecules')
    p.add_argument('--include-late',action='store_true',help='also read the 42 late frames')
    p.add_argument('--fresh-late',action='store_true',help='use duplicates.py output for the 42 late frames')
    p.add_argument('--updated',action='store_true',help='include #388, W and both flip rounds, omit Z0')
    args = p.parse_args()
    args.include_late |= args.fresh_late or args.updated
    threshold = args.threshold
    if not 1<=threshold<=150:
        p.error('threshold must be between 1 and 150')
    candidates = list(recompute(args.include_late,args.fresh_late,args.updated))
    print('model pool count ref_u core_u E_u ref_i core_i E_i G')
    for model in MODELS:
        for public in (True,False):
            group = [r for r in candidates if r[0]==model and (not public or r[1])]
            if args.updated:
                expected = 61 if public else 143
            else:
                expected = (41 if public else 104)+(14 if args.include_late else 0)
            if len(group)!=expected:
                raise ValueError('candidate count')
            best = [None,None]
            for _,_,e,c,ref in group:
                side = int(c>=threshold)
                if best[side] is None or e<best[side][0]-1e-6:
                    best[side] = (e,c,ref)
            labels = [f'{r[2]} {r[1]} {r[0]:.7f}' if r else '- - -' for r in best]
            gap = f'{best[1][0]-best[0][0]:+.6f}' if all(best) else '-'
            print(model,'public' if public else 'all',len(group),*labels,gap)


if __name__=='__main__':
    main()
