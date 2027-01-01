"""Physical contour comparison. Run from this folder."""
import csv, hashlib
from pathlib import Path
import numpy as np
from PIL import Image

leaves = [i for i in range(1,57) if i != 12]
openings = [(f'{a}v', f'{b}r') for a,b in zip(leaves,leaves[1:])]
offsets = (-2,-1,1,2)
focus = {'40r','40v','49r','5v'}

def save(name, rows):
    with open(name+'.csv','w',newline='') as f:
        w = csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        for row in rows:
            w.writerow({k:format(v,'.6f') if isinstance(v,float) else v for k,v in row.items()})

def load():
    with open('sources.csv', newline='', encoding='utf8') as f:
        sources = {(r['scan'],r['page']): r for r in csv.DictReader(f)}
    data = {}
    for scan in 'YD':
        for n in leaves:
            for s in 'rv':
                p = str(n)+s
                record = sources[scan,p]
                path = Path(record['path'])
                if hashlib.sha256(path.read_bytes()).hexdigest() != record['sha256']:
                    print(f'Warning: different file hash for {path}')
                with Image.open(path) as im:
                    rgb = im.convert('RGB')
                w,h = rgb.size
                if (w,h) != (int(record['width']),int(record['height'])):
                    raise ValueError(f'Unexpected dimensions for {path}')
                r,g,b = np.asarray(rgb,dtype=np.int16).transpose(2,0,1)
                blue = (b>r)&(b>g+10)
                edge = blue.copy()
                edge[1:-1,1:-1] &= ~(blue[2:,1:-1] & blue[:-2,1:-1] & blue[1:-1,2:] & blue[1:-1,:-2])
                x,y = round(.1*w),round(.1*h)
                j,i = np.nonzero(edge[y:h-y,x:w-x])
                coords = ((j+y+.5)/h,1-(i+x+.5)/w)
                data[scan,p] = (coords,255-np.asarray(rgb.convert('L')))
    return data

def score(coords,gray):
    y,x = coords
    h,w = gray.shape
    def sample(dy,dx):
        return gray[((y+dy)*h).astype(int),((x+dx)*w).astype(int)].mean()
    center = sample(0,0)
    blank = np.mean([sample(dy,dx) for dy,dx in ((-.02,0),(.02,0),(0,-.02),(0,.02))])
    return center,blank,center-blank

def run():
    data = load()
    rows,summary,by_opening = [],[],[]
    for pair in ('YY','YD','DY','DD'):
        group = []
        for k,opening in enumerate(openings):
            for side,src in enumerate(opening):
                coords = data[pair[0],src][0]
                count = len(coords[0])
                def measure(t):
                    return score(coords,data[pair[1],openings[t][1-side]][1]) if count else (None,)*3
                center,blank,delta = measure(k)
                wrong = {f'd{o:+}':measure(k+o)[2] if 0<=k+o<len(openings) else None for o in offsets}
                vals = [v for v in wrong.values() if v is not None]
                group.append(dict(pair=pair,opening=k+1,src=src,dst=opening[1-side],pixels=count,
                    dark=center,blank=blank,d0=delta,**wrong,
                    excess=delta-np.mean(vals) if vals else None))
        rows.extend(group)
        for key in ['d-2','d-1','d+1','d+2','available','complete']:
            subset = [r for r in group if r['pixels'] and
                      (key=='available' or (key=='complete' and r['d-2'] is not None and r['d+2'] is not None)
                       or r.get(key) is not None)]
            d = np.array([r['d0'] for r in subset])
            e = np.array([r['excess'] if key in ('available','complete') else r['d0']-r[key] for r in subset])
            summary.append(dict(pair=pair,control=key,n=len(d),openings=len({r['opening'] for r in subset}),
                above_blank=int(sum(d>0)),mean_d0=d.mean(),mean_wrong=(d-e).mean(),
                mean_excess=e.mean(),median_excess=np.median(e),wins=int(sum(e>0))))
        for k,(left,right) in enumerate(openings,1):
            valid = [r for r in group if r['opening']==k and r['pixels']]
            by_opening.append(dict(pair=pair,opening=k,left=left,right=right,n=len(valid),
                **{key:np.mean([r[key] for r in valid]) if valid else None for key in ('d0','excess')}))
    save('openings',by_opening)
    assert len(rows)==432 and len({(r['pair'],r['src']) for r in rows})==432
    save('scores',rows)
    save('summary',summary)
    save('focus',[r for r in rows if r['src'] in focus])

if __name__=='__main__':
    run()

