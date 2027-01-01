# SPDX-License-Identifier: CC-BY-4.0
"""Round 531 green sensitivity adapted from all530/run.py."""
import csv
from pathlib import Path

import numpy as np
from imaging import maps, detail, medians

PAIRS = ('YY', 'DY', 'YD', 'DD')


def collect(group, centers):
    if group == 'A':
        leaves = [n for n in range(1, 33) if n != 12]
        templates = ('../combined521/{}.jpg', '../tiles522/f{}.png')
    else:
        leaves = range(33, 57)
        templates = ('../y528/{}.jpg', '../d528/{}.png')
    pages = [(n, side) for n in leaves for side in 'rv']
    raw = {(src,n,side): maps(Path(template.format(f'{n}{side}')))
           for src, template in zip('YD', templates) for n, side in pages}
    counts = np.array([[raw[src,n,side][0] for n,side in pages] for src in 'YD'])
    green = detail(counts[...,0] / counts[...,1])
    patterns = {(src,n,side): green[i,j] for i,src in enumerate('YD')
                for j,(n,side) in enumerate(pages)}
    targets = [(n,side) for n in centers for side in 'rv']
    inputs = []
    for src in 'YD':
        for n,side in targets:
            facing = (n-1,'v') if side == 'r' else (n+1,'r')
            inputs.append((raw[src,n,side][1], np.fliplr(raw[(src,) + facing][0])))
    for tenths in (0, 1, 5, 10):
        colour = np.array([medians(h,c,tenths) for h,c in inputs])
        colour = colour.reshape(2,len(targets),16,16)
        # A nonempty >180 sample also satisfies the >130 availability check.
        valid = np.isfinite(colour).all(axis=0)
        colour = detail(np.where(valid, colour, np.nan))
        data = {key: (value, None) for key,value in patterns.items()}
        for i,src in enumerate('YD'):
            for j,(n,side) in enumerate(targets):
                key = src,n,side
                data[key] = patterns[key], colour[i,j]
        yield tenths / 10, data


def score(data, n, side, pair, d):
    pattern, target = pair
    other, step = ('v', -d) if side == 'r' else ('r', d)
    front = data[target, n, side][1]
    back = np.fliplr(data[target, n, other][1])
    keep = np.isfinite(front) & np.isfinite(back)

    def unit(grid):
        x = grid[keep]
        x = x - x.mean()
        return x / np.linalg.norm(x)

    t, r = unit(front), unit(back)
    first = data[pattern, n + step, other][0]
    second = data[pattern, n - step, other][0]
    v = (unit(np.fliplr(first)) - unit(np.fliplr(second))
         - unit(first) + unit(second))
    f, s, rho = -(v @ t), -(v @ r), t @ r
    return f, s, rho, f - rho * s


def rows():
    for group, centers in [('A', [*range(3, 10), *range(15, 31)]),
                           ('B', range(35, 55))]:
        for alpha, data in collect(group, centers):
            for n in centers:
                for side in 'rv':
                    for pair in PAIRS:
                        for d in (1, 2):
                            yield (group, n, side, pair, d, alpha,
                                   *score(data, n, side, pair, d))


def check_primary(result):
    zero = {row[:5]: row[6:] for row in result if row[5] == 0}
    for source in ('color530', 'check530'):
        with open(f'../{source}/scores.csv', newline='') as file:
            reader = csv.reader(file)
            next(reader)
            ref = {(g,int(n),side,p,int(d)): tuple(map(float,values))
                   for g,n,side,p,d,*values in reader}
        assert zero.keys() == ref.keys()
        error = np.abs([np.subtract(zero[key], ref[key]) for key in zero])
        print(source, 'max absolute errors F S rho E', error.max(axis=0))
        assert not error.any()


if __name__ == '__main__':
    result = list(rows())
    assert len(result) == len({row[:6] for row in result}) == 2752
    assert np.isfinite([row[5:] for row in result]).all()
    check_primary(result)
    with open('scores.csv', 'w', newline='', encoding='utf8') as file:
        writer = csv.writer(file)
        writer.writerow(['group', 'leaf', 'side', 'pair', 'd', 'alpha', 'F', 'S', 'rho', 'E'])
        writer.writerows(result)
    print(len(result), 'rows written')
