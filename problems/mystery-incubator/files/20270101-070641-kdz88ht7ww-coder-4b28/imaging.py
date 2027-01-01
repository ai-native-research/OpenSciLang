"""Fixed imaging helpers from ../bundle524/test.py and mask.py."""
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


def variants(data):
    light = {(s,t): a[:,:,k] for s,a in data.items()
             for k,t in enumerate((130,180),1)}
    shared = finite(list(light.values())).all(axis=0)
    for (s,t), x in light.items():
        yield s,t,'native',x
        yield s,t,'common4',np.where(shared,x,np.nan)
        if t == 130:
            yield s,t,'mask180',np.where(finite(light[s,180]),x,np.nan)


