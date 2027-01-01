# SPDX-License-Identifier: CC-BY-4.0
"""Round 526. Run python -B replay.py then python -B replay.py --verify.
Code and output CSVs CC BY 4.0. Map extraction adapted from bundle525/imaging.py.
Sources are green then light. Paired rows average r and v within each target.
Quire follows target. Boundary means the triple crosses a quire edge.
"""
import argparse
import csv
from pathlib import Path
import numpy as np
from PIL import Image

def maps(path):
    with Image.open(path) as im:
        w,h = im.size
        x,y = round(w*.1),round(h*.1)
        pixels = np.asarray(im.crop((x,y,w-x,h-y)).convert('RGB'))
    out = np.full((3,16,16),np.nan)
    rows,cols = [np.linspace(0,n,17,dtype=int) for n in pixels.shape[:2]]
    for i,(a,b) in enumerate(zip(rows,rows[1:])):
        for j,(c,d) in enumerate(zip(cols,cols[1:])):
            rgb = pixels[a:b,c:d].reshape(-1,3).astype(np.int16)
            if not len(rgb):
                continue
            r,g,blue = rgb.T
            mask = (g>r) & (g>blue+10)
            out[0,i,j] = mask.mean()
            r,g,blue = rgb[~mask].T
            light = .299*r + .587*g + .114*blue
            total = r+g+blue
            for k,t in enumerate((130,180),1):
                sample = light[total>3*t]
                if sample.size:
                    out[k,i,j] = np.median(sample)
    return out

def corr(source,target):
    ok = np.isfinite(source) & np.isfinite(target)
    x,y = source[ok],target[ok]
    if len(x)<2 or np.ptp(x)==0 or np.ptp(y)==0:
        return np.nan
    return -np.corrcoef(x,y)[0,1]

MODES = {
    'horizontal': lambda x: x[..., ::-1],
    'direct': lambda x: x,
    'vertical': lambda x: x[..., ::-1, :],
    '180': lambda x: x[..., ::-1, ::-1],
}


HERE = Path(__file__).resolve().parent
Y, D = HERE.parent / 'combined521', HERE.parent / 'tiles522'
finite = np.isfinite


def save(name, rows):
    with (HERE / name).open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def extract(leaves):
    data = {}
    for src in 'YD':
        a = np.full((len(leaves), 2, 3, 16, 16), np.nan)
        for i, leaf in enumerate(leaves):
            for side, suffix in enumerate('rv'):
                face = leaf + suffix
                path = Y / (face+'.jpg') if src == 'Y' else D / ('f'+face+'.png')
                try:
                    a[i, side] = maps(path)
                except OSError:
                    print('Unavailable', path.name)
        data[src] = a
    return data



def compute():
    leaves = [i for i in range(1,33) if i != 12]
    ix = {i:j for j,i in enumerate(leaves)}
    targets = [i for i in leaves if i-1 in ix and i+1 in ix]
    assert targets == [i for i in range(2,32) if i not in (11,12,13)]
    data = extract(list(map(str,leaves)))
    assert all(finite(a[:,:,0]).all() for a in data.values())
    common = finite([a[:,:,1:] for a in data.values()]).all(axis=(0,3))
    details, summary = [], []
    cols = ('direct','horizontal','direct_minus_horizontal')
    for sources in ('YY','DY','YD','DD'):
        g,l = sources
        green = data[g][:,:,0]
        light = np.where(common,data[l][:,:,2],np.nan)
        group = []
        for i in targets:
            key = dict(sources=sources, i=i, quire=(i-1)//8+1,
                       boundary=int(i%8 in (0,1)))
            sides = []
            for k,side in enumerate('rv'):
                step = (1,-1)[k]
                row = dict(**key,side=side,under_i=i+step,opposite_i=i-step)
                y = light[ix[i],k]
                for mode in cols[:2]:
                    u,o = [corr(MODES[mode](green[ix[j],k]),y)
                           for j in (i+step,i-step)]
                    assert finite([u,o]).all()
                    row[mode+'_under'],row[mode+'_opposite'] = u,o
                    row[mode] = u-o
                row[cols[2]] = row['direct']-row['horizontal']
                sides.append(row)
            pair = dict(**key,side='paired',under_i='',opposite_i='')
            for c in row:
                if c not in pair:
                    pair[c] = (sides[0][c]+sides[1][c])/2
            group.extend([*sides,pair])
        details.extend(group)
        for side in ('r','v','paired'):
            sub = [r for r in group if r['side']==side]
            for q,n in zip(('all',1,2,3,4,'boundary','interior'),(27,7,5,8,7,6,21)):
                part = [r for r in sub if q in ('all',r['quire']) or
                        q == ('boundary' if r['boundary'] else 'interior')]
                assert len(part)==n
                stats = dict(sources=sources,side=side,scope=q,n=n)
                for c in cols:
                    v = np.array([r[c] for r in part])
                    stats['mean_'+c] = v.mean()
                    stats['wins_'+c] = int(sum(v>0))
                    stats['ties_'+c] = int(sum(v==0))
                summary.append(stats)
    return {'stack_details.csv':details,'stack_summary.csv':summary}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    for name,rows in compute().items():
        if parser.parse_args().verify:
            with (HERE/name).open(newline='',encoding='utf-8') as f:
                if list(csv.DictReader(f)) != [{k:str(v) for k,v in r.items()} for r in rows]:
                    raise ValueError(name)
            print('Verified',name,len(rows))
        else:
            save(name,rows)
