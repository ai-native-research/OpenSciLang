"""Run with python check.py ../art520"""
import csv
import sys
from itertools import product
from pathlib import Path

import numpy as np
from PIL import Image

PAIRS = [(2,7),(3,6),(9,16),(10,15),(11,14),(17,24),
         (18,23),(19,22),(25,32),(27,30),(49,56),(51,54)]
UNIT = 10**12

def features(path):
    with Image.open(path) as im:
        w,h = im.size
        x,y = w//10,h//10
        rgb = np.asarray(im.crop((x,y,w-x,h-y)).convert("RGB"), dtype=np.int16)
    excess = rgb[:,:,1] - np.maximum(rgb[:,:,0], rgb[:,:,2])
    rows,cols = [np.arange(17)*d//16 for d in excess.shape]
    out = np.empty((2,16,16))
    for i,j in product(range(16), repeat=2):
        cell = excess[rows[i]:rows[i+1],cols[j]:cols[j+1]]
        out[:,i,j] = (cell>20).mean(), ((cell>=1)&(cell<=10)).mean()
    return out

def main(root):
    leaves = sorted(k for pair in PAIRS for k in pair)
    assert len(set(leaves)) == len(leaves) == 24
    assert {p.stem for p in root.glob("*.jpg")} == {f"{k}{s}" for k in leaves for s in "rv"}
    maps = np.array([[features(root/f"{k}{s}.jpg") for s in "rv"] for k in leaves])
    maps -= maps.mean(axis=0)
    # Reverse channel order on versos so each product pairs strong with faint.
    def score(r,v):
        return round(float(np.mean(maps[r,0]*maps[v,1,::-1]))*UNIT)
    def delta(a,b):
        r,v = leaves.index(a),leaves.index(b)
        return round(float(np.mean(maps[r,0,:,:,::-1]*maps[v,1,::-1]))*UNIT)-score(r,v)

    choices = []
    with open("pairs.csv","w",newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["leaf_a","leaf_b","aa","bb","ab","ba","true_mean","swapped_mean","advantage","advantage_sum"])
        for a,b in PAIRS:
            aa,bb,ab,ba = delta(a,a),delta(b,b),delta(a,b),delta(b,a)
            keep,swap = aa+bb,ab+ba
            choices.append((keep,swap))
            writer.writerow([a,b,*(f"{x/UNIT:.12f}" for x in (aa,bb,ab,ba)),
                             *(f"{x/(2*UNIT):.13f}" for x in (keep,swap,keep-swap)),
                             f"{(keep-swap)/UNIT:.12f}"])
    totals = [sum(config) for config in product(*choices)]
    obs = totals[0]
    assert len(totals)==4096 and sum(totals)==2048*sum(map(sum,choices))
    hits = sum(t>=obs for t in totals)
    mu = sum(totals)/4096
    print("observed",obs/(24*UNIT),"null",mu/(24*UNIT),"excess",(obs-mu)/(24*UNIT))
    print("ge",hits,"ties",totals.count(obs),"total",len(totals),"p",hits/4096,
          "positive sheets",sum(k>s for k,s in choices))

if __name__ == "__main__":
    main(Path(sys.argv[1]))
