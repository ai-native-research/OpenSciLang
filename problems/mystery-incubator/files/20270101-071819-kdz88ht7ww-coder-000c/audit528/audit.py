"""Round 528 physical imaging. Run here with python -B audit.py.
CC BY 4.0 for code and output CSVs. Sources ordered green, light.
Blank scores indicate missing input. Aggregates use complete paired leaves.
"""
import csv
from pathlib import Path
import numpy as np
from PIL import Image

pairs = ('YY', 'DY', 'YD', 'DD')
groups = {'all': (35,54), '35-40': (35,40), '41-48': (41,48),
          '49-54': (49,54), 'clean35-46': (35,46)}


def extract(path):
    with Image.open(path) as im:
        x, y = (round(n * .1) for n in im.size)
        pixels = np.asarray(im.crop((x,y,im.width-x,im.height-y)).convert('RGB'))
    rows, cols = (np.arange(17)*n//16 for n in pixels.shape[:2])
    coverage = np.empty((16,16))
    light = np.full_like(coverage, np.nan)
    for a, (top,bottom) in enumerate(zip(rows,rows[1:])):
        for b, (left,right) in enumerate(zip(cols,cols[1:])):
            cell = pixels[top:bottom,left:right].astype('i2')
            r,g,blue = np.moveaxis(cell,2,0)
            green = (g > r) & (g > blue + 10)
            coverage[a,b] = green.sum()/green.size
            # Any qualifying pixel at 180 also qualifies at 130.
            bright = cell[(~green) & (r+g+blue > 540)]
            if len(bright):
                R,G,B = bright.T
                light[a,b] = np.median(R*.299 + G*.587 + B*.114)
    return coverage, light


def detail(x):
    n = np.arange(16)
    adjacent = (abs(n[:,None]-n) <= 1).astype(float)
    total = adjacent @ np.nan_to_num(x) @ adjacent.T
    count = adjacent @ np.isfinite(x) @ adjacent.T
    return x - total/count.clip(min=1)


def load():
    greens, lights, missing = {}, {}, []
    for i in range(33,57):
        for side in 'rv':
            face = f'{i}{side}'
            raw = {}
            for src,path in [('Y',Path('../y528',face+'.jpg')),
                             ('D',Path('../d528',face+'.png'))]:
                if not path.is_file():
                    missing.append(str(path))
                    continue
                g,raw[src] = extract(path)
                greens[src,i,side] = detail(g)
            if len(raw)==2:
                common = np.isfinite(raw['Y']) & np.isfinite(raw['D'])
                for src,x in raw.items():
                    lights[src,i,side] = detail(np.where(common,x,np.nan))
    print('Missing inputs',len(missing),*missing)
    return greens,lights


def contrast(light, preferred, other, mirror):
    valid = np.isfinite(light)
    def score(g, flip):
        sample = np.fliplr(g) if flip else g
        value = -np.corrcoef(light[valid],sample[valid])[0,1]
        if not np.isfinite(value):
            raise ValueError('Undefined correlation')
        return value
    def margin(flip):
        return score(preferred,flip)-score(other,flip)
    return margin(mirror)-margin(not mirror)


def save(name, rows):
    with open(name+'.csv','w',newline='',encoding='utf-8') as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    green,light = load()
    faces,leaves,summary = [],[],[]
    for pair in pairs:
        g,l = pair
        for i in range(35,55):
            leaf = dict(sources=pair,i=i)
            for d in (1,2):
                for side,reverse,step in [('r','v',d),('v','r',-d)]:
                    target = light.get((l,i,side))
                    row = dict(sources=pair,i=i,d=d,side=side,
                               cells=None if target is None else np.isfinite(target).sum())
                    for metric,s,k in [('S',side,step),('F',reverse,-step)]:
                        a,b = (green.get((g,j,s)) for j in (i+k,i-k))
                        row[metric] = (None if any(x is None for x in (target,a,b))
                                       else contrast(target,a,b,metric=='F'))
                    faces.append(row)
                for m in 'SF':
                    values = [r[m] for r in faces[-2:]]
                    leaf[m+str(d)] = None if None in values else np.mean(values)
            for m in 'SF':
                a,b = leaf[m+'1'],leaf[m+'2']
                leaf[m+'1-'+m+'2'] = None if None in (a,b) else a-b
            leaves.append(leaf)
        for group,(lo,hi) in groups.items():
            subset = [r for r in leaves if r['sources']==pair and lo<=r['i']<=hi
                      and None not in r.values()]
            stats = dict(sources=pair,group=group,n=len(subset),expected=hi-lo+1)
            for key in list(leaf)[2:]:
                vals = [r[key] for r in subset]
                stats['mean_'+key] = np.mean(vals) if vals else None
                stats['positive_'+key] = sum(v>0 for v in vals) if vals else None
            summary.append(stats)
    assert (len(faces),len(leaves),len(summary)) == (320,80,20)
    save('audit',faces)
    save('leaves',leaves)
    save('summary',summary)


if __name__ == '__main__':
    main()
