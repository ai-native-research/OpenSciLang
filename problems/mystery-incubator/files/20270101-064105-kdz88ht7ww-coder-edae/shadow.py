"""Run python shadow.py images with NumPy and Pillow."""
from pathlib import Path
import csv
import numpy as np
from PIL import Image

sizes = (16, 8, 32)
folder = Path(__import__('sys').argv[1])
leaves = sorted(int(p.stem[:-1]) for p in folder.glob('*r.jpg'))
assert len(leaves) > 0 and set(leaves) == {int(p.stem[:-1]) for p in folder.glob('*v.jpg')}
quires = np.array([(f-1)//8+1 for f in leaves])
data = {n: np.empty((len(leaves),2,2,n,n)) for n in sizes}

for i,f in enumerate(leaves):
    for s,side in enumerate('rv'):
        with Image.open(folder/f'{f}{side}.jpg') as im:
            w,h = im.size
            x,y = round(.1*w),round(.1*h)
            rgb = np.asarray(im.crop((x,y,w-x,h-y)).convert('RGB'),dtype=np.int16)
        r,g,b = rgb.transpose(2,0,1)
        green = (g>r)&(g>b+10)
        keep = ~green & (r+g+b>390)
        lum = .299*r+.587*g+.114*b
        for n in sizes:
            yy,xx = [np.linspace(0,d,n+1,dtype=int) for d in r.shape]
            for a in range(n):
                for c in range(n):
                    sl = np.s_[yy[a]:yy[a+1],xx[c]:xx[c+1]]
                    pixels = lum[sl][keep[sl]]
                    data[n][i,s,:,a,c] = green[sl].mean(), np.median(pixels) if pixels.size else np.nan

def score(x,y):
    valid = np.isfinite(x)&np.isfinite(y)
    k = valid.sum()
    if k < 2:
        return np.nan,k
    a,b = x[valid],-y[valid]
    a,b = a-a.mean(), b-b.mean()
    denom = np.linalg.norm(a)*np.linalg.norm(b)
    return (a@b/denom if denom else np.nan),k

def rank(vals,i):
    z = vals[i]
    if not np.isfinite(z):
        return np.nan
    return 1+(vals>z).sum()+((vals==z).sum()-1)/2

def save(name,rows):
    with open(name,'w',newline='') as out:
        writer = csv.DictWriter(out,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)

pairs,results = [],[]
for n,d in data.items():
    print(n,'missing',np.isnan(d).sum(),'of',48*n*n)
    for q in np.unique(quires):
        group = d[quires==q]
        count = np.isfinite(group).sum(axis=0)
        d[quires==q] -= np.nansum(group,axis=0)/np.maximum(count,1)
    for i,f in enumerate(leaves):
        same = quires==quires[i]
        other = same & (np.arange(len(leaves))!=i)
        row = dict(grid=n,leaf=f,quire=quires[i],candidates=same.sum())
        for mode in ('mirror','plain'):
            scores = []
            for j,v in enumerate(leaves):
                p = dict(grid=n,recto=f,verso=v,within=int(same[j]),mode=mode)
                for name,u,t,s in [('rv',i,j,0),('vr',j,i,1)]:
                    src = d[u,s,0]
                    p[name],p[name+'_cells'] = score(src[:,::-1] if mode=='mirror' else src,d[t,1-s,1])
                p['both'] = (p['rv']+p['vr'])/2
                pairs.append(p)
                scores.append([p['rv'],p['vr'],p['both']])
            for key,vals in zip(('rv','vr','both'),np.array(scores).T):
                prefix = mode+'_'+key
                row[prefix] = vals[i]
                row[prefix+'_decoy'] = np.nanmean(vals[other])
                row[prefix+'_rank'] = rank(np.where(same,vals,np.nan),i)
                row[prefix+'_allrank'] = rank(vals,i)
        results.append(row)
save('brightness_pairs.csv',pairs)
save('brightness.csv',results)
for n in sizes:
    subset = [r for r in results if r['grid']==n]
    for mode in ('mirror','plain'):
        for key in ('rv','vr','both'):
            a,b,c,e = np.array([[r[mode+'_'+key+k] for k in ('','_decoy','_rank','_allrank')] for r in subset]).T
            print(n,mode,key,*np.round([a.mean(),b.mean(),(a-b).mean(),c.mean(),e.mean()],4),sum(c==1),sum(e==1),sum(a>b),sum(a>0))
print('undefined',sum(not np.isfinite(p['both']) for p in pairs))
