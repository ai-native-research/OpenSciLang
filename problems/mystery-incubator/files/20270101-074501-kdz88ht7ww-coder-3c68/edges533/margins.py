"""Fixed registration on physical margin proxies. Run beside sources.csv."""
import csv, hashlib
from pathlib import Path
import numpy as np
from PIL import Image

leaves = [i for i in range(1,57) if i != 12]
def q(p): return (int(p[:-1])-1)//8+1

def save(name, rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        for row in rows:
            w.writerow({k:format(v,'.6f') if isinstance(v,float) else v for k,v in row.items()})

def read(r):
    p=r['page']
    path=Path(r['path'])
    if hashlib.sha256(path.read_bytes()).hexdigest()!=r['sha256']:
        print('Different hash',path)
    with Image.open(path) as im:
        im=im.convert('RGB')
    # Mirror all versos. x=0 lies at the spine end of each image.
    if p.endswith('v'): im=im.transpose(Image.Transpose.FLIP_LEFT_RIGHT)
    g=np.asarray(im.convert('L'))
    h,w=g.shape
    assert (w,h)==(int(r['width']),int(r['height']))
    m=g[:,w//4:3*w//4]>75
    top=np.median(m.argmax(axis=0))
    base=h-np.median(m[::-1].argmax(axis=0))
    spine=np.median(g[h//5:4*h//5,2:w//12],axis=0).argmin()+2.5
    red,green,blue=np.asarray(im,dtype=np.int16).transpose(2,0,1)
    ink=(blue>red)&(blue>green+10)
    edge=ink.copy()
    edge[1:-1,1:-1]&=~(ink[2:,1:-1]&ink[:-2,1:-1]&ink[1:-1,2:]&ink[1:-1,:-2])
    y,x=np.nonzero(edge)
    # Same source points for both transforms, away from stacked sheets.
    keep=(x+.5>=.15*w)&(x+.5<=.85*w)&(y+.5>=.1*h)&(y+.5<=.9*h)
    y,x=y[keep]+.5,x[keep]+.5
    return dict(frame=(0,0,h,w),margin=(top,spine,base-top,base-top),
        dark=255-g,y=y,x=x)

def score(s,t,method):
    a,b,c,d=s[method]
    e,f,h,w=t[method]
    y=e+(s['y']-a)*h/c
    x=f+(s['x']-b)*w/d
    image=t['dark']
    H,W=image.shape
    def sample(dy,dx):
        i,j=np.floor(y+dy).astype(int),np.floor(x+dx).astype(int)
        assert (i>=0).all() and (j>=0).all() and (i<H).all() and (j<W).all()
        return image[i,j].mean()
    return sample(0,0)-np.mean([sample(dy,dx) for dy,dx in
        ((-.02*H,0),(.02*H,0),(0,-.02*W),(0,.02*W))])

def main():
    with open('sources.csv',newline='') as f:
        data={(r['scan'],r['page']):read(r) for r in csv.DictReader(f)}
    save('anchors',[dict(scan=a,page=p,head=s['margin'][0],gutter=s['margin'][1],
        height=s['margin'][2],n=len(s['y'])) for (a,p),s in data.items()])
    results=[]
    for pair in ['YY','YD','DY','DD']:
        for method in ['frame','margin']:
            for i,j in zip(leaves,leaves[1:]):
                left,right=f'{i}v',f'{j}r'
                for src,dst in [(left,right),(right,left)]:
                    s=data[pair[0],src]
                    n=len(s['x'])
                    if not n: continue
                    rev=src[:-1]+dst[-1]
                    others=[str(l)+dst[-1] for l in leaves if str(l)+dst[-1] not in {rev,dst}
                            and q(str(l)+dst[-1])==q(dst)]
                    def measure(p):return score(s,data[pair[1],p],method)
                    wrong=np.mean([measure(p) for p in others])
                    face,back=measure(dst),measure(rev)
                    results.append(dict(pair=pair,method=method,opening=i,src=src,dst=dst,
                        srcQ=q(src),dstQ=q(dst),n=n,controls=' '.join(others),wrong=wrong,
                        face=face,reverse=back,faceEx=face-wrong,reverseEx=back-wrong,
                        selfEx=measure(src)-wrong))
    save('contrasts',results)
    tables=[]
    for pair in ['YY','YD','DY','DD','pooled']:
        for method in ['frame','margin']:
            for threshold in [1,100]:
                for group in ['all','boundary','internal']+list(range(1,8)):
                    rows=[r for r in results if (pair=='pooled' or r['pair']==pair)
                          and r['method']==method and r['n']>=threshold
                          and group in ['all','boundary' if r['srcQ']!=r['dstQ'] else 'internal',r['dstQ']]]
                    if not rows:continue
                    ids=sorted(set(r['opening'] for r in rows))
                    out=dict(pair=pair,method=method,minN=threshold,group=group,openings=len(ids))
                    for key in ['faceEx','reverseEx','selfEx']:
                        a=np.array([np.mean([r[key] for r in rows if r['opening']==k]) for k in ids])
                        out.update({key:a.mean(),key+'Median':np.median(a),key+'Wins':int(sum(a>0))})
                    tables.append(out)
    save('aggregate',tables)

if __name__=='__main__':main()
