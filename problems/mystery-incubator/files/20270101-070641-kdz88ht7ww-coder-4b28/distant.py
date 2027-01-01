"""Run python -B distant.py and python -B distant.py --verify."""
import argparse
import csv
from itertools import combinations
import numpy as np
from imaging import HERE, MODES, corr, extract, save, variants


def design():
    pairs, used = [], set()
    for q in range(1, 5):
        base = 8*(q-1)
        for i, j in combinations(range(2, 9), 2):
            a, b = base+i, base+j
            leaves = {a, b, a-1, b-1}
            if j-i < 3 or 12 in leaves:
                continue
            assert len(leaves) == 4
            primary = (i, j) in ((2, 6), (4, 8))
            if primary:
                assert used.isdisjoint(leaves)
                used.update(leaves)
            pairs.append(dict(quire=q, r1=a, r2=b, v1=a-1, v2=b-1,
                              distance=j-i, primary=int(primary)))
    assert len(pairs) == 36 and len(used) == 28
    return pairs


def compute():
    pairs = design()
    leaves = sorted({p[k] for p in pairs for k in ('r1','r2','v1','v2')})
    index = {x:i for i,x in enumerate(leaves)}
    data = extract(list(map(str, leaves)))
    assert all(np.isfinite(x[:,:,0]).all() for x in data.values())
    light = {s:x for s,t,m,x in variants(data) if t == 180 and m == 'common4'}
    rows, summary = [], []
    for mode in ('horizontal','vertical','direct'):
        for sources in ('YY','DY','YD','DD'):
            key = dict(mode=mode, sources=sources)
            g, l = sources
            green = MODES[mode](data[g][:,:,0])

            def score(r,v):
                assert r != v
                i,j = index[r],index[v]
                return (corr(green[i,0],light[l][j,1]) +
                        corr(green[j,1],light[l][i,0]))/2

            group = []
            for pair in pairs:
                a,b,c,d = (pair[k] for k in ('r1','r2','v1','v2'))
                aa,bb,ab,ba = score(a,c),score(b,d),score(a,d),score(b,c)
                true, cross = aa+bb, ab+ba
                assert np.isfinite([true,cross]).all()
                group.append(dict(**key, **pair, s11=aa,s22=bb,s12=ab,s21=ba,
                                  true=true,cross=cross,delta=true-cross))
            rows.extend(group)
            for subset in ('primary','secondary'):
                values = np.array([[r['true'],r['cross'],r['delta']] for r in group
                                   if subset == 'secondary' or r['primary']])
                diff = values[:,2]
                summary.append(dict(**key,subset=subset,n=len(diff),
                    wins=int(sum(diff>0)),ties=int(sum(diff==0)),
                    mean_true=values[:,0].mean(),mean_cross=values[:,1].mean(),
                    mean_delta=diff.mean()))
    return {'distant_pairs.csv':rows, 'distant_summary.csv':summary}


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
