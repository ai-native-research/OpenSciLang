"""Round 526 physical imaging. CC BY 4.0 (code and generated CSVs).
Run here: python -B stack.py then python -B stack.py --verify
Y = combined521, D = tiles522. Sources ordered green then light.
Detail subtracts the finite in-bounds 3x3 mean including center.
Common4 masks target light before filtering. Green uses all cells.
"""
import csv
import sys
from pathlib import Path
import numpy as np
from PIL import Image

targets = sorted(set(range(2,32)) - {11,12,13})
verify = sys.argv[1:] == ['--verify']
if sys.argv[1:] and not verify:
    raise SystemExit(__doc__)


def measure(path):
    with Image.open(path) as im:
        w,h = im.size
        x,y = round(w*.1),round(h*.1)
        a = np.asarray(im.crop((x,y,w-x,h-y)).convert('RGB'), dtype=np.int16)
    h,w = a.shape[:2]
    result = np.full((3,16,16), np.nan)
    for i,j in np.ndindex(16,16):
        r,g,b = a[i*h//16:(i+1)*h//16,j*w//16:(j+1)*w//16].reshape(-1,3).T
        green = (g>r) & (g-b>10)
        result[0,i,j] = green.mean()
        for k,limit in enumerate((390,540),1):
            use = (~green) & (r+g+b>limit)
            if use.any():
                result[k,i,j] = np.median(.299*r[use]+.587*g[use]+.114*b[use])
    return result


def detail(a):
    windows = np.lib.stride_tricks.sliding_window_view(
        np.pad(a,1,constant_values=np.nan),(3,3))
    out = a - np.nansum(windows,axis=(2,3))/np.maximum(
        1,np.isfinite(windows).sum(axis=(2,3)))
    if verify:
        for i,j in zip(*np.where(np.isfinite(a))):
            patch = a[max(i-1,0):i+2,max(j-1,0):j+2]
            assert abs(out[i,j] - (a[i,j]-patch[np.isfinite(patch)].mean())) < 1e-10
    return out


def score(g,l):
    valid = np.isfinite(l)
    x,y = g[valid],l[valid]
    u,v = x-x.mean(),y-y.mean()
    value = -(u@v)/np.sqrt((u@u)*(v@v))
    assert np.isfinite(value)
    if verify:
        assert abs(value+np.corrcoef(x,y)[0,1]) < 1e-12
    return float(value)


def output(name,rows):
    if verify:
        with open(name,newline='') as f:
            reader = csv.DictReader(f)
            assert reader.fieldnames == list(rows[0])
            assert list(reader) == [{k:str(v) for k,v in r.items()} for r in rows]
        print('Verified',name,len(rows))
    else:
        with open(name,'w',newline='') as f:
            writer = csv.DictWriter(f,fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)


maps = {}
for n in sorted({i+d for i in targets for d in (-1,0,1)}):
    for side in 'rv':
        face = str(n)+side
        pair = [measure(Path('../combined521')/(face+'.jpg')),
                measure(Path('../tiles522')/('f'+face+'.png'))]
        shared = np.isfinite(np.array(pair)[:,1:]).all(axis=(0,1))
        for src,(green,_,light) in zip('YD',pair):
            assert np.isfinite(green).all()
            light = np.where(shared,light,np.nan)
            maps['raw',src,n,side] = green,light
            maps['detail',src,n,side] = detail(green),detail(light)

rows,summary = [],[]
assert len(targets)==27 and len(maps)==248
for control in ('raw','detail'):
    for mix in ('YY','DY','YD','DD'):
        key = dict(control=control,sources=mix)
        deltas = []
        for i in targets:
            for side,step in [('r',1),('v',-1)]:
                under,opp = i+step,i-step
                assert (under,opp) == ((i+1,i-1) if side=='r' else (i-1,i+1))
                light = maps[control,mix[1],i,side][1]
                row = dict(**key,i=i,side=side,under=under,opposite=opp,
                           cells=int(np.isfinite(light).sum()))
                for mode,stride in [('direct',1),('horizontal',-1)]:
                    a,b = [score(maps[control,mix[0],j,side][0][:,::stride],light)
                           for j in (under,opp)]
                    row[mode+'_under'],row[mode+'_opposite'] = a,b
                    row[mode+'_delta'] = a-b
                row['direct_minus_horizontal'] = row['direct_delta']-row['horizontal_delta']
                rows.append(row)
                deltas.append([row['direct_delta'],row['horizontal_delta'],row['direct_minus_horizontal']])
        for label,values in zip(('direct','horizontal','direct_minus_horizontal'),np.array(deltas).T):
            leaves = values.reshape(27,2).mean(axis=1)
            summary.append(dict(**key,contrast=label,mean=float(values.mean()),
                r_mean=float(values[::2].mean()),v_mean=float(values[1::2].mean()),
                positive_faces=int(sum(values>0)),faces=54,
                positive_leaves=int(sum(leaves>0)),leaves=27))
assert len(rows)==432 and len(summary)==24
output('stack.csv',rows)
output('summary.csv',summary)
