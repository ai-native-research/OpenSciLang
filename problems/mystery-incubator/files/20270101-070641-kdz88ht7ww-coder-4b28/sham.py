"""Run python -B sham.py, then python -B sham.py --verify."""
import argparse
import csv
import numpy as np
from imaging import HERE, MODES, corr, extract, save, variants


def design():
    pairs = []
    for q in range(1, 5):
        for i, j in ((2, 6), (3, 7)):
            a, b = 8*(q-1)+i, 8*(q-1)+j
            if 12 in {a, b, a-1, b-1, a+1, b+1}:
                continue
            for step in (-1, 1):
                c, d = a+step, b+step
                assert sorted(abs(x-y) for x, y in
                              ((a,c),(b,d),(a,d),(b,c))) == [1,1,3,5]
                assert all((x-1)//8 == q-1 for x in (a,b,c,d))
            pairs.append((q,a,b))
    assert [(a,b) for _,a,b in pairs] == [
        (2,6),(3,7),(10,14),(18,22),(19,23),(26,30),(27,31)]
    return pairs


def compute():
    pairs = design()
    leaves = sorted({x+s for _,a,b in pairs for x in (a,b) for s in (-1,0,1)})
    index = {x:i for i,x in enumerate(leaves)}
    data = extract(list(map(str, leaves)))
    assert all(np.isfinite(x[:,:,0]).all() for x in data.values())
    light = {s:x for s,t,m,x in variants(data) if t == 180 and m == 'common4'}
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
            for q,a,b in pairs:
                row = dict(**key, quire=q, a=a, b=b)
                for label, step in (('facing',-1),('sham',1)):
                    c,d = a+step,b+step
                    aa,bb,ab,ba = score(a,c),score(b,d),score(a,d),score(b,c)
                    assert np.isfinite([aa,bb,ab,ba]).all()
                    terms = dict(v1=c,v2=d,s11=aa,s22=bb,s12=ab,s21=ba,
                                 delta=(aa+bb)-(ab+ba))
                    row.update({label+'_'+k:v for k,v in terms.items()})
                row['difference'] = row['facing_delta']-row['sham_delta']
                group.append(row)
            rows.extend(group)
            stats = dict(**key, n=len(group))
            for col in ('facing_delta','sham_delta','difference'):
                values = np.array([row[col] for row in group])
                stats['mean_'+col] = values.mean()
                stats['positive_'+col] = int(sum(values>0))
                stats['ties_'+col] = int(sum(values==0))
            summary.append(stats)
    assert len(rows)==56 and len(summary)==8
    return {'sham_details.csv':rows, 'sham_summary.csv':summary}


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
