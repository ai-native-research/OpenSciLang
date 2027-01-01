# SPDX-License-Identifier: CC-BY-4.0
"""OpenSciLang Round 531 sensitivity adapted from all530 signed R-G extraction adapted from test528/imaging.py, adapted from Round 526 faces.py and stack.py."""
import warnings
import numpy as np
from PIL import Image

def maps(path):
    with Image.open(path) as im:
        w,h = im.size
        x,y = round(w*.1),round(h*.1)
        pixels = np.asarray(im.crop((x,y,w-x,h-y)).convert('RGB'))
    counts = np.zeros((16,16,2), dtype=np.int64)
    hist = np.zeros((16,16,511), dtype=np.int64)
    rows,cols = [np.linspace(0,n,17,dtype=int) for n in pixels.shape[:2]]
    for i,(a,b) in enumerate(zip(rows,rows[1:])):
        for j,(c,d) in enumerate(zip(cols,cols[1:])):
            rgb = pixels[a:b,c:d].reshape(-1,3).astype(np.int16)
            if not len(rgb):
                continue
            r,g,blue = rgb.T
            mask = (g>r) & (g>blue+10)
            counts[i,j] = mask.sum(), len(rgb)
            eligible = ~mask & (r + g + blue > 540)
            hist[i,j] = np.bincount((r-g)[eligible]+255, minlength=511)
    return counts, hist


def medians(hist, facing, tenths):
    """Split each bin between its original value and eight units lower."""
    green, total = facing[..., 0, None], facing[..., 1, None]
    shifted = tenths * green
    weights = np.zeros((*hist.shape[:-1], 519), dtype=np.int64)
    weights[..., :511] = hist * shifted
    weights[..., 8:] += hist * (10 * total - shifted)
    np.cumsum(weights, axis=-1, out=weights)
    mass = weights[..., -1:]
    assert np.array_equal(mass, hist.sum(axis=-1, keepdims=True) * (10 * total))
    half = mass // 2  # integer scale guarantees even mass
    lo = (weights >= half).argmax(axis=-1)
    hi = (weights > half).argmax(axis=-1)
    return np.where(mass[..., 0] > 0, (lo + hi) / 2 - 263, np.nan)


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
