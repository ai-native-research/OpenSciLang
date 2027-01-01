"""Round 526 physical imaging. CC BY 4.0.
Applies to this script and both output CSVs. Adapted from OpenSciLang
Voynich round 525 imaging.py. Run python -B faces.py then repeat with --verify.
Sources = green then light. Score = negative Pearson r. Delta = facing
minus nonfacing. Gain = horizontal delta minus direct delta. Equal target weights.
"""
import argparse
import warnings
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


def detail(x):
    padded = np.pad(x, ((0,0), (0,0), (1,1), (1,1)), constant_values=np.nan)
    windows = np.lib.stride_tricks.sliding_window_view(padded, (3,3), axis=(-2,-1))
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', 'Mean of empty slice', RuntimeWarning)
        result = x - np.nanmean(windows, axis=(-2,-1))
    assert np.array_equal(finite(result), finite(x))
    for i,j in [(0,0),(7,6),(15,15)]:
        block = x[...,max(0,i-1):i+2,max(0,j-1):j+2]
        ok = finite(x[...,i,j])
        np.testing.assert_allclose(result[...,i,j][ok],
            x[...,i,j][ok] - np.nanmean(block[ok], axis=(-2,-1)), atol=1e-12)
    return result


def compute():
    targets = sorted(set(range(2,32)) - {11,12,13})
    leaves = sorted({i+d for i in targets for d in (-1,0,1)})
    data = extract(list(map(str, leaves)))
    green = {s:a[:,:,0] for s,a in data.items()}
    assert all(finite(x).all() for x in green.values())
    common = np.logical_and.reduce([finite(a[:,:,k]) for a in data.values() for k in (1,2)])
    light = {s:np.where(common,a[:,:,2],np.nan) for s,a in data.items()}
    rows, summary = [], []
    for control in ('raw','detail'):
        if control == 'detail':
            green, light = [{s:detail(x) for s,x in maps_.items()} for maps_ in (green,light)]
        for sources in ('YY','DY','YD','DD'):
            g,l = sources
            key = dict(control=control, sources=sources)
            group = []
            for side,step in enumerate((-1,1)):
                suffix = 'rv'[side]
                for i in targets:
                    f,n = i+step,i-step
                    y = light[l][leaves.index(i),side]
                    row = dict(**key, side=suffix, target=str(i)+suffix,
                               facing=str(f)+'vr'[side], nonfacing=str(n)+'vr'[side],
                               cells=int(finite(y).sum()))
                    for mode in ('horizontal','direct'):
                        a,b = [corr(MODES[mode](green[g][leaves.index(j),1-side]),y)
                               for j in (f,n)]
                        assert finite([a,b]).all()
                        row[mode+'_facing'],row[mode+'_nonfacing'] = a,b
                        row[mode+'_delta'] = a-b
                    row['gain'] = row['horizontal_delta']-row['direct_delta']
                    group.append(row)
            rows.extend(group)
            for side in ('r','v','pooled'):
                part = [r for r in group if side=='pooled' or r['side']==side]
                stats = dict(**key,side=side,n=len(part))
                for col in list(group[0])[7:]:
                    x = np.array([r[col] for r in part])
                    stats['mean_'+col] = x.mean()
                    if col.endswith('delta') or col=='gain':
                        stats['positive_'+col] = int(sum(x>0))
                        stats['ties_'+col] = int(sum(x==0))
                summary.append(stats)
    assert len(rows)==432 and len(summary)==24
    return {'faces_details.csv':rows,'faces_summary.csv':summary}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify',action='store_true')
    verify = parser.parse_args().verify
    for name,rows in compute().items():
        if verify:
            with (HERE/name).open(newline='',encoding='utf-8') as stream:
                reader = csv.DictReader(stream)
                if reader.fieldnames != list(rows[0]) or list(reader) != [
                        {k:str(v) for k,v in row.items()} for row in rows]:
                    raise ValueError(name)
            print('Verified',name,len(rows))
        else:
            save(name,rows)
