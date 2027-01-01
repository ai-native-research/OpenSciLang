"""Run python -B block.py or python -B block.py --verify."""
import argparse
import csv
import numpy as np
from mask import HERE, extract, variants, save
from test import MODES, corr


def design():
    faces, used, blocks = set(), set(), []
    for q in range(1, 5):
        first = 8*q - 7
        for a in range(first+1, first+7, 2):
            b = a+1
            leaves = {a-1, a, b}
            if 12 in leaves:
                continue
            group = {(a,'r'), (b,'r'), (a-1,'v'), (b-1,'v')}
            assert not faces.intersection(group)
            faces.update(group)
            keep = used.isdisjoint(leaves)
            if keep:
                used.update(leaves)
            blocks.append(dict(quire=q, r1=a, r2=b, v1=a-1, v2=b-1,
                               disjoint=int(keep)))
    assert len(faces) == 44 and len(used) == 24
    return blocks, sorted({i for i,_ in faces})


def compute():
    blocks, leaves = design()
    index = {x:i for i,x in enumerate(leaves)}
    data = extract(list(map(str, leaves)))
    light = {s:x for s,t,m,x in variants(data) if t == 180 and m == 'common4'}
    assert all(np.isfinite(x[:,:,0]).all() for x in data.values())
    rows, summary = [], []
    for mode in ('horizontal','direct'):
        for sources in ('YY','DY','YD','DD'):
            key = dict(mode=mode, sources=sources)
            g, l = sources
            green = MODES[mode](data[g][:,:,0])
            def score(r,v):
                i,j = index[r],index[v]
                return (corr(green[i,0],light[l][j,1]) +
                        corr(green[j,1],light[l][i,0]))/2
            group = []
            for block in blocks:
                a,b,c,d = (block[k] for k in ('r1','r2','v1','v2'))
                aa,bb,ab,ba = score(a,c),score(b,d),score(a,d),score(b,c)
                true, cross = aa+bb, ab+ba
                assert np.isfinite([true,cross]).all()
                group.append(dict(**key, **block, s11=aa,s22=bb,s12=ab,s21=ba,
                                  true=true,cross=cross,delta=true-cross))
            rows.extend(group)
            for subset in ('all','disjoint'):
                values = np.array([[r['true'],r['cross'],r['delta']] for r in group
                                   if subset == 'all' or r['disjoint']])
                diff = values[:,2]
                summary.append(dict(**key,subset=subset,n=len(diff),
                    wins=int(sum(diff>0)),ties=int(sum(diff==0)),
                    mean_true=values[:,0].mean(),mean_cross=values[:,1].mean(),
                    mean_delta=diff.mean()))
    return {'block_blocks.csv':rows, 'block_summary.csv':summary}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    for name, rows in compute().items():
        if args.verify:
            with (HERE/name).open(newline='',encoding='utf-8') as stream:
                expected = [{k:str(v) for k,v in row.items()} for row in rows]
                if list(csv.DictReader(stream)) != expected:
                    raise ValueError(name)
            print('Verified', name, len(rows))
        else:
            save(name,rows)
