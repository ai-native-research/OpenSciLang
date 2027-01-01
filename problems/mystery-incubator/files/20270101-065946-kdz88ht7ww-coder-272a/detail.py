"""Run python -B detail.py, optionally with --verify for reference and edge checks."""
import argparse
import csv
import numpy as np
from mask import HERE, extract, variants, save
from test import corr

ANCHORS = [i for i in range(2,32) if i not in (11,12,13)]
LEAVES = sorted({i+d for i in ANCHORS for d in (-1,0,1)})
INDEX = {i:k for k,i in enumerate(LEAVES)}


def reference():
    with (HERE/'split_pairs.csv').open(newline='') as f:
        return {(r['green']*2,int(r['recto'])):
                [float(r[k]) for k in ('previous','following','delta')]
                for r in csv.DictReader(f) if r['green']==r['brightness']
                and r['threshold']=='180' and r['mode']=='horizontal'
                and r['direction']=='both'}


def directional(g, light, axis, verify):
    x = g[:, ::-1]
    if axis is None:
        return corr(x, light)
    score = corr(np.diff(x,axis=axis), np.diff(light,axis=axis))
    if verify:
        # Enumerate edges in aligned coordinates, indexing original green directly.
        dy,dx = int(axis==0),int(axis==1)
        edges = [(g[y+dy,15-x0-dx]-g[y,15-x0], light[y+dy,x0+dx]-light[y,x0])
                 for y in range(16-dy) for x0 in range(16-dx)
                 if np.isfinite(light[y,x0]) and np.isfinite(light[y+dy,x0+dx])]
        np.testing.assert_allclose(score,corr(*np.array(edges).T),rtol=0,atol=1e-12)
    return score


def main(verify):
    data = extract([str(i) for i in LEAVES])
    ref = reference() if verify else {}
    rows, summary = [], []
    for s,t,mask,light in variants(data):
        if (t,mask)!=(180,'common4'):
            continue
        green = data[s][:,:,0]
        assert np.isfinite(green).all()
        for mode,axis in [('control',None),('horizontal',1),('vertical',0)]:
            key = dict(source=s*2,mode=mode)
            block = []
            for i in ANCHORS:
                r = INDEX[i]
                def pair(v):
                    rv = directional(green[r,0],light[v,1],axis,verify)
                    vr = directional(green[v,1],light[r,0],axis,verify)
                    return (rv+vr)/2
                a,b = pair(INDEX[i-1]),pair(INDEX[i+1])
                block.append((a,b,a-b))
                if verify and axis is None:
                    np.testing.assert_allclose(block[-1],ref[s*2,i],rtol=0,atol=1e-12)
                rows.append(dict(**key,recto=i,facing=a,following=b,delta=a-b))
            assert len(block)==27 and np.isfinite(block).all()
            f,n,d = np.array(block).T
            summary.append(dict(**key,n=len(d),wins=sum(d>0),ties=sum(d==0),
                                mean_facing=f.mean(),mean_following=n.mean(),mean_delta=d.mean()))
    assert len(rows)==162 and len(summary)==6
    save('detail_per_leaf.csv',rows)
    save('detail_summary.csv',summary)
    if verify:
        print('Verified 54 control contrasts and 432 directional edge scores.')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--verify',action='store_true')
    main(parser.parse_args().verify)
