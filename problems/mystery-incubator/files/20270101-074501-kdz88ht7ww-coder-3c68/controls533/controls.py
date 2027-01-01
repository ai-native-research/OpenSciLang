"""Adapted from OpenSciLang round 532 run.py, CC BY 4.0. Run from this folder."""
import csv, hashlib
from pathlib import Path
import numpy as np
from PIL import Image

leaves = [i for i in range(1,57) if i != 12]
openings = [(f'{a}v', f'{b}r') for a,b in zip(leaves,leaves[1:])]
offsets = (-2,-1,1,2)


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

def score(coords,gray,shift):
    y,x = coords
    h,w = gray.shape
    def sample(dy,dx):
        return gray[((y+dy)*h).astype(int),((x+dx)*w).astype(int)].mean()
    center = sample(0,0)
    blank = np.mean([sample(dy,dx) for dy,dx in ((-shift,0),(shift,0),(0,-shift),(0,shift))])
    return center,blank,center-blank


def gathering(p):
    return (int(p[:-1])-1)//8+1

def run():
    data = load()
    rows=[]
    for pair in ('YY','YD','DY','DD'):
        for k,opening in enumerate(openings):
            for side,src in enumerate(opening):
                coords = data[pair[0],src][0]
                count = len(coords[0])
                if count==0:
                    continue
                dst=opening[1-side]
                rev=src[:-1]+dst[-1]
                old=[openings[k+o][1-side] for o in offsets if 0<=k+o<len(openings)]
                near=[p for p in old if p!=rev]
                local=[str(n)+dst[-1] for n in leaves if gathering(str(n)+dst[-1])==gathering(src)
                       and str(n)+dst[-1] not in (dst,rev)]
                assert len(near)>=1 and len(local)>=5
                for shift in [.02,.05]:
                    val={p:score(coords,data[pair[1],p][1],shift)[2]
                         for p in sorted(set([dst,rev]+old+local))}
                    mean=lambda pages:np.mean([val[p] for p in pages])
                    rows.append(dict(pair=pair,shift=shift,opening=k+1,src=src,dst=dst,rev=rev,
                        quire=gathering(src),cross=int(gathering(src)!=gathering(dst)),
                        pixels=count,rev_in_old=int(rev in old),old_n=len(old),
                        near=' '.join(near),local=' '.join(local),
                        face=val[dst],back=val[rev],wrong_near=mean(near),wrong_local=mean(local),
                        old_face=val[dst]-mean(old),new_face=val[dst]-mean(near),
                        new_back=val[rev]-mean(near),local_face=val[dst]-mean(local),
                        local_back=val[rev]-mean(local)))
    save('controls',rows)
    summary=[]
    for shift in [.02,.05]:
        for pair in ('YY','YD','DY','DD','all'):
            subset=[r for r in rows if r['shift']==shift and (pair=='all' or pair==r['pair'])]
            for key,ss in [('all',subset),('within',[r for r in subset if not r['cross']]),
                           ('cross',[r for r in subset if r['cross']]),
                           ('100px',[r for r in subset if r['pixels']>=100])]+[
                           (f'Q{i}',[r for r in subset if r['quire']==i and not r['cross']]) for i in range(1,8)]:
                if not ss: continue
                def means(col,by):
                    return np.array([np.mean([r[col] for r in ss if r[by]==v]) for v in sorted(set(r[by] for r in ss))])
                d=dict(shift=shift,pair=pair,subset=key,rows=len(ss),sources=len(set(r['src'] for r in ss)),
                       openings=len(set(r['opening'] for r in ss)),incl=sum(r['rev_in_old'] for r in ss))
                for c in ('old_face','new_face','new_back','local_face','local_back'):
                    x=means(c,'src')
                    d[c+'_row']=np.mean([r[c] for r in ss])
                    d[c+'_opening']=means(c,'opening').mean()
                    d[c+'_source']=x.mean()
                    d[c+'_median']=np.median(x)
                    d[c+'_wins']=int(sum(x>0))
                summary.append(d)
    save('breakdown',summary)

if __name__=='__main__':
    run()
