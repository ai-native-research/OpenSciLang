"""Replay with python mirror.py ../art520 (Pillow and NumPy)."""
import csv
import sys
from pathlib import Path
from itertools import permutations
from math import factorial, prod
import numpy as np
from PIL import Image

root = Path(sys.argv[1])
leaves = sorted(int(p.stem[:-1]) for p in root.glob('*r.jpg'))
assert len(leaves)==24 and set(p.stem for p in root.glob('*.jpg'))=={f'{i}{s}' for i in leaves for s in 'rv'}
# Sampled folios in Q1-Q4 and Q7, eight numbered leaves per quire here.
quires = (np.array(leaves)-1)//8+1
groups = [np.flatnonzero(quires==q) for q in sorted(set(quires))]
assert list(map(len,groups))==[4,6,6,4,4]
scale = 10**12
grids = (16,8,32)
maps = {n:[] for n in grids}
for leaf in leaves:
    for side in 'rv':
        with Image.open(root/f'{leaf}{side}.jpg') as im:
            w,h = im.size
            x,y = w//10,h//10
            r,g,b = np.asarray(im.crop((x,y,w-x,h-y)).convert('RGB'),dtype=np.int16).transpose(2,0,1)
        e = np.minimum(g-r,g-b)
        for n in grids:
            a,c = np.arange(n+1)*e.shape[0]//n,np.arange(n+1)*e.shape[1]//n
            area = np.outer(np.diff(a),np.diff(c))
            def share(mask):
                return np.add.reduceat(np.add.reduceat(mask,a[:-1],axis=0),c[:-1],axis=1)/area
            maps[n].append([share(e>20),share((e>=1)&(e<=10))])

orders = [np.array(list(permutations(idx))) for idx in groups]
total = prod(factorial(len(idx)) for idx in groups)
def exact(m):
    # Independent verso permutations. Partition Q2,Q7 vs Q1,Q3,Q4.
    sums = [m[idx,order].sum(axis=1) for idx,order in zip(groups,orders)]
    left = np.add.outer(sums[1],sums[4]).ravel()
    right = np.add.outer(np.add.outer(sums[0],sums[2]),sums[3]).ravel()
    right.sort()
    assert len(left)*len(right)==total
    hits = int((len(right)-np.searchsorted(right,m.trace()-left,side='left')).sum())
    assert 1<=hits<=total
    return hits, sum(z.mean() for z in sums)/len(leaves)/scale

with open('summary.csv','w',newline='') as out,open('leaves.csv','w',newline='') as detail:
    sw,dw = csv.writer(out),csv.writer(detail)
    sw.writerow(['grid','pair','orientation','observed','null_mean','above_null','ge','total','p_upper','positive_leaves'])
    dw.writerow(['grid','pair','leaf','quire','mirror','same','difference','difference_null_mean','ge','candidates'])
    for n in grids:
        data = np.array(maps[n]).reshape(len(leaves),2,2,n,n)
        data -= data.mean(axis=0,keepdims=True)
        rs,rf,vs,vf = data[:,0,0],data[:,0,1],data[:,1,0],data[:,1,1]
        def scores(a,b):
            return np.stack([np.einsum('ijk,ljk->il',u,b)/n**2 for u in (a[:,:,::-1],a)])
        forward,reverse = scores(rs,vf),scores(rf,vs)
        for label,pair in [('pooled',(forward+reverse)/2),('RsVf',forward),('RfVs',reverse),('RsVs',scores(rs,vs)),('pooled_minus_control',(forward+reverse)/2-scores(rs,vs))]:
            mir,same = np.rint(pair*scale).astype(np.int64)
            delta = mir-same
            for name,m in [('mirror',mir),('same',same),('difference',delta)]:
                hits,mu = exact(m)
                obs = m.trace()/len(leaves)/scale
                sw.writerow([n,label,name,obs,mu,obs-mu,hits,total,hits/total,int((m.diagonal()>0).sum())])
            for i,leaf in enumerate(leaves):
                candidates = delta[i,quires==quires[i]]
                dw.writerow([n,label,leaf,quires[i],mir[i,i]/scale,same[i,i]/scale,delta[i,i]/scale,candidates.mean()/scale,int((candidates>=delta[i,i]).sum()),len(candidates)])
