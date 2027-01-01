"""Run python -B color.py then python -B color.py --verify."""
import argparse
import csv
import numpy as np
from PIL import Image
from mask import HERE, Y, D, extract, variants, save
from test import corr, MODES, mean

ANCHORS = [i for i in range(2, 32) if i not in (11, 12, 13)]
LEAVES = sorted({i+d for i in ANCHORS for d in (-1, 0, 1)})
INDEX = {i:k for k,i in enumerate(LEAVES)}


def colors(path):
    with Image.open(path) as im:
        w,h = im.size
        x,y = round(w*.1), round(h*.1)
        rgb = np.asarray(im.crop((x,y,w-x,h-y)).convert('RGB'), dtype=np.int16)
    r,g,b = rgb.transpose(2,0,1)
    hi = np.maximum(np.maximum(r,g),b)
    dark = (hi < 120) & (hi - np.minimum(np.minimum(r,g),b) < 40)
    red = (r > g+25) & (r > b+25)
    rows,cols = [np.linspace(0,n,17,dtype=int) for n in r.shape]
    return np.array([[[mask[a:b,c:d].mean() for c,d in zip(cols,cols[1:])]
                      for a,b in zip(rows,rows[1:])] for mask in (dark,red)])


def calculate():
    data = extract(list(map(str, LEAVES)))
    pairs, summary = [], []
    for s,t,support,light in variants(data):
        if (t,support) != (180,'common4'):
            continue
        extra = np.array([[colors(Y/f'{i}{side}.jpg' if s=='Y' else D/f'f{i}{side}.png')
                           for side in 'rv'] for i in LEAVES])
        for name,p in [('green',data[s][:,:,0]),('dark',extra[:,:,0]),('red',extra[:,:,1])]:
            assert np.isfinite(p).all()
            for mode,transform in [('mirrored','horizontal'),('direct','direct')]:
                key = dict(source=s*2,predictor=name,mode=mode)
                x = MODES[transform](p)
                def score(i,j):
                    r,v = INDEX[i],INDEX[j]
                    return (corr(x[r,0],light[v,1])+corr(x[v,1],light[r,0]))/2
                scores = np.array([[score(i,i-1),score(i,i+1)] for i in ANCHORS])
                delta = scores[:,0]-scores[:,1]
                for i,(f,o),z in zip(ANCHORS,scores,delta):
                    pairs.append(dict(**key,recto=i,facing=f,other=o,delta=z))
                summary.append(dict(**key,n=np.isfinite(delta).sum(),wins=(delta>0).sum(),
                                    ties=(delta==0).sum(),mean_delta=mean(delta),
                                    nonfinite_scores=(~np.isfinite(scores)).sum(),
                                    nonfinite_deltas=(~np.isfinite(delta)).sum()))
    return {'color_pairs.csv':pairs,'color_summary.csv':summary}


def read(path):
    with path.open(newline='',encoding='utf-8') as f:
        return list(csv.DictReader(f))


def verify(tables):
    for name,rows in tables.items():
        assert read(HERE/name) == [{k:str(v) for k,v in row.items()} for row in rows]
    pairs = tables['color_pairs.csv']
    assert len(pairs)==324 and len(tables['color_summary.csv'])==12
    ref = {(r['green']+r['brightness'],r['mode'],int(r['recto'])):r
           for r in read(HERE/'split_pairs.csv')
           if r['threshold']=='180' and r['direction']=='both'}
    for row in pairs:
        if row['predictor']=='green':
            mode = 'horizontal' if row['mode']=='mirrored' else 'identity'
            old = ref[row['source'],mode,row['recto']]
            np.testing.assert_allclose([row[k] for k in ('facing','other','delta')],
                [float(old[k]) for k in ('previous','following','delta')],rtol=0,atol=1e-12)
    print('Verified 324 rows, 12 summaries and 108 green controls')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    tables = calculate()
    if args.verify:
        verify(tables)
    else:
        for name,rows in tables.items():
            save(name,rows)
