"""Physical colour sensitivity. Run from audit531 with Python, NumPy and Pillow."""
import csv
from itertools import product
import numpy as np
from PIL import Image

LEVELS = (0, 0.1, 0.5, 1)
TENTHS = np.array([0, 1, 5, 10], dtype=np.int64)[:, None, None]
FIELDS = 'group leaf side pair d alpha F S rho E'.split()
SETS = {
    'A': ([*range(3,10), *range(15,31)], ('../combined521/{}.jpg','../tiles522/f{}.png')),
    'B': (range(35,55), ('../y528/{}.jpg','../d528/{}.png'))
}

def extract(path, target):
    with Image.open(path) as im:
        w, h = im.size
        dx, dy = round(w*.1), round(h*.1)
        rgb = np.asarray(im.crop((dx,dy,w-dx,h-dy)).convert('RGB'), dtype=np.int16)
    r,g,b = np.moveaxis(rgb, 2, 0)
    green = (g > r) & (g > b+10)
    edges = [np.arange(17)*length//16 for length in r.shape]
    y,x = edges
    counts = np.add.reduceat(np.add.reduceat(green,y[:-1],axis=0),x[:-1],axis=1)
    area = np.outer(np.diff(y),np.diff(x))
    hist = None
    if target:
        # Every eligible 180 sample also passes 130. Empty 180 cells are invalid.
        eligible = (~green) & (r+g+b > 540)
        hist = np.empty((16,16,511), np.int64)
        diff = r-g+255
        for i,j in np.ndindex(16,16):
            sl = np.s_[y[i]:y[i+1],x[j]:x[j+1]]
            hist[i,j] = np.bincount(diff[sl][eligible[sl]], minlength=511)
    return counts,area,hist

def medians(hist, facing):
    count, area = (a[:,::-1] for a in facing[:2])
    den = 10*area
    moved = TENTHS*count
    # Histogram indices 0..518 correspond to -263..255.
    mass = np.zeros((*moved.shape,519), dtype=np.int64)
    mass[...,8:] = hist*(den-moved)[...,None]
    mass[...,:-8] += hist*moved[...,None]
    np.cumsum(mass,axis=-1,out=mass)
    total = mass[...,-1]
    assert np.all(total == hist.sum(axis=-1)*den)
    half = total[...,None]//2
    lo = (mass < half + total[...,None]%2).argmin(axis=-1)
    hi = (mass > half).argmax(axis=-1)
    return np.where(total>0, (lo+hi)*.5-263, np.nan)

def local(a):
    padded = np.pad(a, [(0,0)]*(a.ndim-2)+[(1,1)]*2, constant_values=np.nan)
    neighbors = np.stack([padded[...,i:i+16,j:j+16] for i,j in np.ndindex(3,3)])
    return a - np.nansum(neighbors,axis=0)/np.maximum(1,np.isfinite(neighbors).sum(axis=0))

def measure(t,h,a,b):
    mask = np.isfinite(t) & np.isfinite(h)
    def normalize(m):
        u = m[mask]
        u -= u.mean()
        return u / np.sqrt(u @ u)
    t,h = normalize(t),normalize(h)
    def contrast(m):
        return normalize(m[:,::-1])-normalize(m)
    v = contrast(a)-contrast(b)
    f,s,rho = -v@t, -v@h, t@h
    return f,s,rho,f-s*rho

def generate(group, centers, paths):
    leaves = sorted({n+k for n in centers for k in range(-2,3)})
    pages = {(src,n,side): extract(path.format(str(n)+side),n in centers)
             for src,path in zip('YD',paths) for n,side in product(leaves,'rv')}
    pattern = {key:local(c/size) for key,(c,size,_) in pages.items()}
    for n in centers:
        colour = {}
        for side,other,step in [('r','v',-1),('v','r',1)]:
            stack = np.stack([medians(pages[src,n,side][2],pages[src,n+step,other])
                              for src in 'YD'])
            valid = np.isfinite(stack).all(axis=0)
            assert (valid==valid[0]).all()
            colour[side] = dict(zip('YD',local(np.where(valid,stack,np.nan))))
        for side,other,step in [('r','v',-1),('v','r',1)]:
            for pair,d in product(('YY','DY','YD','DD'),(1,2)):
                src,dst = pair
                a,b = (pattern[src,n+sign*step*d,other] for sign in (1,-1))
                for k,alpha in enumerate(LEVELS):
                    t = colour[side][dst][k]
                    h = colour[other][dst][k,:,::-1]
                    yield group,n,side,pair,d,alpha,*measure(t,h,a,b)

if __name__ == '__main__':
    rows = [row for group,args in SETS.items() for row in generate(group,*args)]
    assert len(rows)==len({r[:6] for r in rows})==2752
    assert np.isfinite([r[6:] for r in rows]).all()
    with open('scores.csv','w',newline='') as out:
        writer = csv.writer(out)
        writer.writerow(FIELDS)
        writer.writerows(rows)
    print(len(rows))

