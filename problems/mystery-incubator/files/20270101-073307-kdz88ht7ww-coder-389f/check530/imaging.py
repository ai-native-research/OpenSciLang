# SPDX-License-Identifier: CC-BY-4.0
"""OpenSciLang Round 530 signed R-G extraction adapted from test528/imaging.py, adapted from Round 526 faces.py and stack.py."""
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
            contrast = r - g  # signed int16 before taking the median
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
