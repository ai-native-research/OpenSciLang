"""Green facing patterns and signed background colour, round 530."""
import csv
from pathlib import Path

import numpy as np
from imaging import maps, detail

PAIRS = ('YY', 'DY', 'YD', 'DD')


def collect(group):
    if group == 'A':
        leaves = [n for n in range(1, 33) if n != 12]
        templates = ('../combined521/{}.jpg', '../tiles522/f{}.png')
    else:
        leaves = range(33, 57)
        templates = ('../y528/{}.jpg', '../d528/{}.png')
    pages = [(n, side) for n in leaves for side in 'rv']
    raw = np.array([[maps(Path(template.format(f'{n}{side}')))
                     for n, side in pages] for template in templates])
    green = detail(raw[:, :, 0])
    valid = np.isfinite(raw[:, :, 1:]).all(axis=(0, 2))
    colour = detail(np.where(valid, raw[:, :, 2], np.nan))
    return {(src, n, side): (green[i, j], colour[i, j])
            for i, src in enumerate('YD') for j, (n, side) in enumerate(pages)}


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
        data = collect(group)
        for n in centers:
            for side in 'rv':
                for pair in PAIRS:
                    for d in (1, 2):
                        yield (group, n, side, pair, d, *score(data, n, side, pair, d))


if __name__ == '__main__':
    result = list(rows())
    assert len(result) == len({row[:5] for row in result}) == 688
    assert np.isfinite([row[5:] for row in result]).all()
    with open('scores.csv', 'w', newline='', encoding='utf8') as file:
        writer = csv.writer(file)
        writer.writerow(['group', 'leaf', 'side', 'pair', 'd', 'F', 'S', 'rho', 'E'])
        writer.writerows(result)
    print(len(result), 'rows written')
