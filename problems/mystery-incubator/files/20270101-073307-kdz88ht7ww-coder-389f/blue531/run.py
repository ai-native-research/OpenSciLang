# SPDX-License-Identifier: CC-BY-4.0
"""Blue facing test adapted from ../all530/run.py."""
import csv
from pathlib import Path

import numpy as np
from imaging import maps, detail

PAIRS = ('YY', 'DY', 'YD', 'DD')


def collect(group):
    if group == 'A':
        leaves = [n for n in range(1, 33) if n != 12]
        templates = ('../combined521/{}.jpg', '../tiles522/f{}.png')
    else:
        leaves = range(33, 57)
        templates = ('../y528/{}.jpg', '../d528/{}.png')
    pages = [(n, side) for n in leaves for side in 'rv']
    def read(path):
        if path.exists(): return maps(path)
        print("Missing",path)
        return np.full((3,16,16), np.nan)
    raw = np.array([[read(Path(template.format(f'{n}{side}')))
                     for n, side in pages] for template in templates])
    blue = detail(raw[:, :, 0])
    valid = np.isfinite(raw[:, :, 1:]).all(axis=(0, 2))
    colour = detail(np.where(valid, raw[:, :, 2], np.nan))
    return {(src, n, side): (blue[i, j], colour[i, j])
            for i, src in enumerate('YD') for j, (n, side) in enumerate(pages)}



CENTERS = {'A': [*range(3,10), *range(15,31)], 'B': list(range(35,55))}

def score(data, group, n, side, pair, d):
    p,t = pair
    other, step = ('v', -d) if side == 'r' else ('r', d)
    a,b = f'{n+step}{other}', f'{n-step}{other}'
    front = data[f'{t}{n}{side}'][1]
    back = np.fliplr(data[f'{t}{n}{other}'][1])
    keep = np.isfinite(front) & np.isfinite(back)
    errors = []
    def unit(grid,label):
        x = grid[keep]
        if not x.size or not np.isfinite(x).all():
            errors.append(label+' missing')
        elif np.ptp(x)==0:
            errors.append(label+' constant')
        else:
            x = x-x.mean()
            return x/np.linalg.norm(x)
        return np.full(x.shape,np.nan)
    T,H = unit(front,'target'),unit(back,'reverse')
    first,second = data[p+a][0],data[p+b][0]
    M = unit(np.fliplr(first),'facing mirrored')
    U = unit(first,'facing direct')
    N = unit(np.fliplr(second),'control mirrored')
    W = unit(second,'control direct')
    rho = T@H
    def measures(v):
        if not keep.any(): return (np.nan,)*3
        f,s = -(v@T),-(v@H)
        return f,s,f-rho*s
    f,s,e = measures(M-N-U+W)
    return dict(group=group,leaf=n,side=side,pair=pair,d=d,facing=a,control=b,
                cells=int(keep.sum()),status=' | '.join(errors) or 'ok',
                mirrorF=measures(M)[0],mirrorE=measures(M)[2],
                facingE=measures(M-U)[2],controlE=measures(N-W)[2],
                F=f,S=s,rho=rho if keep.any() else np.nan,E=e)

def write(name,rows):
    with open(name+'.csv','w',newline='',encoding='utf8') as out:
        w=csv.DictWriter(out,fieldnames=rows[0])
        w.writeheader()
        for row in rows:
            w.writerow({k:'' if isinstance(v,float) and not np.isfinite(v) else v
                        for k,v in row.items()})

def summarize(rows):
    index={(r['pair'],r['leaf'],r['side'],r['d']):r for r in rows}
    for group,ns in {**CENTERS,'all':sum(CENTERS.values(),[])}.items():
        for pair in PAIRS:
            for metric in ('F1','E1','E2','deltaE','facingE1','mirrorE1'):
                values=[]
                for n in ns:
                    sides=[]
                    for side in 'rv':
                        r,s=[index[pair,n,side,d] for d in (1,2)]
                        x=(r['E']-s['E'] if metric=='deltaE' else
                           (r if metric[-1]=='1' else s)[metric[:-1]])
                        if np.isfinite(x): sides.append(x)
                    values.append(sides)
                for minimum in (1,2):
                    subset=[v for v in values if len(v)>=minimum]
                    means=[np.mean(v) for v in subset]
                    yield dict(group=group,pair=pair,metric=metric,min_sides=minimum,
                               eligible=len(ns),sides=sum(map(len,subset)),centers=len(means),
                               positive=sum(x>0 for x in means),mean=np.mean(means) if means else None)

def report(data):
    rows=[score(data,g,n,side,p,d) for g,ns in CENTERS.items() for n in ns
          for side in 'rv' for p in PAIRS for d in (1,2)]
    assert len(rows)==688
    for r in rows:
        assert (r['status']=='ok') == np.isfinite(r['E'])
        np.testing.assert_allclose(r['E'],r['facingE']-r['controlE'],atol=1e-12)
    write('scores',rows)
    write('focus',[r for r in rows if r['d']==1 and (r['leaf'],r['side']) in [(6,'r'),(5,'v')]])
    write('summary',list(summarize(rows)))
    write('pages',[dict(page=k,pattern_cells=int(np.isfinite(x).sum()),
                        pattern='missing' if not np.isfinite(x).all() else
                        'constant' if np.ptp(x)==0 else 'variable',
                        background_cells=int(np.isfinite(y).sum())) for k,(x,y) in data.items()])

if __name__=='__main__':
    data={s+str(n)+side:np.array(v) for group in 'AB'
          for (s,n,side),v in collect(group).items()}
    np.savez('maps.npz',**data)
    report(data)
    from PIL import Image
    counts=[]
    for src,template in zip('YD',('../combined521/{}.jpg','../tiles522/f{}.png')):
        for page in ('5v','6r'):
            with Image.open(template.format(page)) as im:
                w,h=im.size
                x,y=round(w*.1),round(h*.1)
                r,g,b=np.asarray(im.crop((x,y,w-x,h-y)).convert('RGB'),dtype=np.int16).T
            mask=(b>r)&(b>g+10)
            bounds=[np.linspace(0,n,17,dtype=int) for n in mask.shape]
            cells=[(i+1,j+1) for j,(a,c) in enumerate(zip(bounds[0],bounds[0][1:]))
                   for i,(u,v) in enumerate(zip(bounds[1],bounds[1][1:])) if mask[a:c,u:v].any()]
            counts.append(dict(scan=src,page=page,pixels=mask.size,blue=int(mask.sum()),row_col=cells))
    write('pixels',counts)

