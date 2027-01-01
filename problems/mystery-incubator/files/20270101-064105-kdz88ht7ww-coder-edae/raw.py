"""python raw.py ../art520  (NumPy, Pillow)"""
import csv
import sys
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

def mean(values):
    finite = values[np.isfinite(values)]
    return finite.mean() if finite.size else np.nan

def main(folder):
    ids = {s:{p.stem[:-1] for p in folder.glob('*'+s+'.jpg')} for s in 'rv'}
    if not ids['r'] or ids['r'] != ids['v']:
        raise ValueError('Expected matched <leaf>r.jpg and <leaf>v.jpg files')
    leaves = sorted(ids['r'],key=lambda z:(len(z),z))
    n = len(leaves)
    data = np.array([[maps(folder/(leaf+s+'.jpg')) for s in 'rv'] for leaf in leaves])
    records = []
    for k,t in enumerate((130,180),1):
        print(t,'missing cells',np.isnan(data[:,:,k]).sum())
        for mode in ('mirror','plain'):
            src = data[:,:,0]
            if mode=='mirror':
                src = src[...,::-1]
            rv,vr = np.empty((2,n,n))
            for i,j in np.ndindex(n,n):
                rv[i,j] = corr(src[i,0],data[j,1,k])
                vr[i,j] = corr(src[j,1],data[i,0,k])
            for direction,matrix in [('rv',rv),('vr',vr),('both',(rv+vr)/2)]:
                for i,vals in enumerate(matrix):
                    z = vals[i]
                    rank = (1+sum(vals>z)+(sum(vals==z)-1)/2 if np.isfinite(z) else np.nan)
                    records.append(dict(leaf=leaves[i],threshold=t,mode=mode,direction=direction,
                        candidates=np.isfinite(vals).sum(),rank=rank,matched=z,
                        decoy_mean=mean(np.delete(vals,i)),all_mean=mean(vals)))
                block = records[-n:]
                print(t,mode,direction,np.isfinite(matrix).sum(),
                      *[round(mean(np.array([r[key] for r in block])),5)
                        for key in ('matched','decoy_mean','rank')],
                      sum(r['rank']==1 for r in block),sum(r['rank']<=5 for r in block),
                      sum(r['matched']>r['decoy_mean'] for r in block))
    with open('raw.csv','w',newline='',encoding='utf-8') as stream:
        writer = csv.DictWriter(stream,fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)

if __name__=='__main__':
    main(Path(sys.argv[1]))
