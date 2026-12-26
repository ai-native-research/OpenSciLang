"""Detect filled markers (blobs that survive morphological opening) inside a plot box.
usage: markers.py PNG x0px x0val x1px x1val y0px y0val y1px y1val box(l,t,r,b) [open_radius]"""
import sys
import numpy as np
from PIL import Image
from scipy import ndimage as ndi

a = sys.argv
img = np.asarray(Image.open(a[1]).convert("RGB")).astype(int)
x0p, x0v, x1p, x1v, y0p, y0v, y1p, y1v = map(float, a[2:10])
l, t, r, b = map(int, a[10].split(","))
rad = int(a[11]) if len(a) > 11 else 9
fx = lambda px: x0v + (px - x0p) * (x1v - x0v) / (x1p - x0p)
fy = lambda py: y0v + (py - y0p) * (y1v - y0v) / (y1p - y0p)
sub = img[t:b, l:r]
ink = sub.min(axis=2) < 170          # anything not near-white (black or coloured)
st = np.zeros((2*rad+1, 2*rad+1), bool)
yy, xx = np.ogrid[-rad:rad+1, -rad:rad+1]; st[(yy**2 + xx**2) <= rad**2] = True
solid = ndi.binary_opening(ink, structure=st)
lab, n = ndi.label(solid)
for i in range(1, n+1):
    ys, xs = np.nonzero(lab == i)
    if len(ys) < 60: continue
    cy, cx = ys.mean() + t, xs.mean() + l
    col = sub[ys, xs].mean(axis=0).round().astype(int)
    print(f"px=({cx:7.1f},{cy:7.1f}) area={len(ys):5d} rgb={tuple(col)}  x={fx(cx):.4f} y={fy(cy):.4f}")
