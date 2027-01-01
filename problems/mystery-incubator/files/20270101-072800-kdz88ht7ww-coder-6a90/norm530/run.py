# SPDX-License-Identifier: CC-BY-4.0
"""OpenSciLang Round 530 normalized colour adapted from check530 adapted from test528/imaging.py, adapted from Round 526 faces.py and stack.py."""
import csv
from pathlib import Path
import warnings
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
            # Both brightness cuts exclude every pixel with R+G == 0.
            denom = r + g
            contrast = np.divide(r - g, denom, out=np.full(r.shape, np.nan),
                                 where=denom > 0)
            total = r+g+blue
            for k,t in enumerate((130,180),1):
                sample = contrast[total>3*t]
                if sample.size:
                    out[k,i,j] = np.median(sample)
    return out

finite = np.isfinite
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
    print('group pair mean_delta_E omit_min omit_max')
    for group in ('A', 'B'):
        for pair in PAIRS:
            scores = {(n, side, d): e for g, n, side, p, d, *_, e in result
                      if g == group and p == pair}
            targets = sorted((n, side) for n, side, d in scores if d == 1)
            delta = np.array([scores[n, side, 1] - scores[n, side, 2]
                              for n, side in targets])
            quires = np.array([(n - 1) // 8 + 1 for n, _ in targets])
            omitted = [delta[quires != q].mean() for q in np.unique(quires)]
            print(group, pair, f'{delta.mean():.6f}', f'{min(omitted):.6f}',
                  f'{max(omitted):.6f}')
