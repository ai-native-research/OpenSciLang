"""python rgb.py . > full.json where . contains Yale JPEGs and sources.csv."""
import argparse
import csv
import hashlib
from itertools import permutations
import json
from pathlib import Path

import numpy as np
from PIL import Image


def profiles(folder,trim):
    with (folder/'sources.csv').open(encoding='utf-8-sig',newline='') as source:
        hashes = {r['page']:r['sha256'] for r in csv.DictReader(source)}
    result = {}
    for i in range(75,85):
        for side in 'rv':
            page = str(i)+side
            file = folder/(page+'.jpg')
            assert hashlib.sha256(file.read_bytes()).hexdigest()==hashes[page]
            with Image.open(file) as im:
                assert im.width == 800 and im.height>=100
                rgb = np.asarray(im.convert('RGB'),dtype=float)
            if side=='v':
                rgb = rgb[:,::-1,:]
            group = np.arange(len(rgb))*100//len(rgb)
            for start,end in [(0,15),(35,65),(60,75)]:
                means = rgb[:,start:end].mean(axis=1)
                bins = np.zeros((100,3))
                np.add.at(bins,group,means)
                bins /= np.bincount(group)[:,None]
                bins = bins[trim:100-trim]
                centered = (bins-bins.mean(axis=0)).ravel()
                norm = np.linalg.norm(centered)
                result[page,start] = centered/norm if norm else centered
    return result


def evaluate(matrix, early, assignments, different):
    observed = matrix[early,early].mean()
    values = matrix[early,assignments].mean(axis=1)
    assert abs(values[0]-observed)<1e-12
    physical = matrix[early,8-early].mean()
    def stats(x):
        return dict(observed=observed,mean=x.mean(),difference=observed-x.mean(),
                    physical=physical,physical_at_least=int((x>=physical-1e-12).sum()),
                    physical_rank=1+int((x>physical+1e-12).sum()),
                    n=len(x),at_least=int((x>=observed-1e-12).sum()),
                    ties=int((np.abs(x-observed)<=1e-12).sum()),maximum=x.max())
    return dict(all=stats(values),exclude_same_leaf=stats(values[different]))


def run(folder,trim=0):
    p = profiles(folder,trim)
    matrices = {}
    for label,start in [('edge',0),('control',60)]:
        # Row i represents (75+i)v, column j represents (76+j)r.
        v_to_r = np.array([[p[f'{i}v',start]@p[f'{j}r',35]
                            for j in range(76,85)] for i in range(75,84)])
        r_to_v = np.array([[p[f'{j}r',start]@p[f'{i}v',35]
                            for j in range(76,85)] for i in range(75,84)])
        matrices[label] = dict(v_to_r=v_to_r,r_to_v=r_to_v,both=(v_to_r+r_to_v)/2)
    matrices['edge_minus_control'] = {k:m-matrices['control'][k]
                                      for k,m in matrices['edge'].items()}
    tests = {}
    for name,early in [('all',np.arange(9)),('no_center',np.delete(np.arange(9),4))]:
        assignments = np.array(list(permutations(early)),dtype=int)
        different = np.all(early != assignments+1,axis=1)
        tests[name] = {label:{k:evaluate(m,early,assignments,different)
                              for k,m in values.items()}
                       for label,values in matrices.items()}
    return dict(trim=trim,tests=tests,matrices={label:{k:m.tolist() for k,m in values.items()}
                                     for label,values in matrices.items()})


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('directory',type=Path)
    parser.add_argument('--trim',type=int,choices=[0,10],default=0)
    args = parser.parse_args()
    print(json.dumps(run(args.directory,args.trim),indent=2))
