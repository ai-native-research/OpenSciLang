"""Round 526. Run python -B own.py with NumPy and Pillow.
CC BY 4.0 for this script and output CSVs. Helpers adapted from
OpenSciLang Voynich bundle525/imaging.py. Images Yale / Voyager (Yale).
Sources give green then light. Scores are negative Pearson correlations.
"""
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




def detail(x):
    padded = np.pad(x, 1, constant_values=np.nan)
    windows = np.lib.stride_tricks.sliding_window_view(padded, (3,3))
    out = x.copy()
    ok = finite(x)
    out[ok] -= np.nanmean(windows[ok], axis=(-2,-1))
    return out


def checked_save(name, rows):
    save(name, rows)
    with (HERE / name).open(newline='', encoding='utf-8') as f:
        assert list(csv.DictReader(f)) == [{k:str(v) for k,v in r.items()} for r in rows]


def main():
    leaves = [str(i) for i in range(2,32) if i not in (11,12,13)]
    data = extract(leaves)
    shared = finite([a[:,:,1:] for a in data.values()]).all(axis=(0,3))
    assert shared.shape == (27,2,16,16)
    assert all(finite(a[:,:,0]).all() for a in data.values())
    rows, summary = [], []
    for pair in ('YY','DY','YD','DD'):
        g,t = pair
        for mode in ('raw','detail'):
            group = []
            for i,leaf in enumerate(leaves):
                for j,side in enumerate('rv'):
                    green = data[g][i,1-j,0]
                    light = np.where(shared[i,j], data[t][i,j,2], np.nan)
                    if mode == 'detail':
                        green, light = detail(green), detail(light)
                    m,d = corr(green[:,::-1],light), corr(green,light)
                    assert finite([m,d]).all()
                    group.append(dict(sources=pair,mode=mode,leaf=leaf,target=side,
                                      cells=finite(light).sum(),mirror=m,direct=d,delta=m-d))
            rows.extend(group)
            for side in ('pooled','r','v'):
                subset = [r for r in group if side=='pooled' or r['target']==side]
                delta = np.array([r['delta'] for r in subset])
                stats = {key:np.mean([r[key] for r in subset]) for key in ('mirror','direct','delta')}
                assert abs(stats['mirror']-stats['direct']-delta.mean()) < 1e-12
                summary.append(dict(sources=pair,mode=mode,target=side,n=len(subset),
                                    **stats,wins=sum(delta>0),ties=sum(delta==0)))
    assert len(rows)==432 and len(summary)==24
    checked_save('own.csv',rows)
    checked_save('own_summary.csv',summary)


if __name__ == '__main__':
    main()

