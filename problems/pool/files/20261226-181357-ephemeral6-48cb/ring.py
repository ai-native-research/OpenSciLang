"""Centroid of ink inside a small window (for isolated hollow/filled markers).
usage: ring.py PNG cx cy half x0px x0val x1px x1val y0px y0val y1px y1val [mode]
mode: dark (default, min channel<120) or red (R>150,G<120)"""
import sys
import numpy as np
from PIL import Image
a = sys.argv
img = np.asarray(Image.open(a[1]).convert("RGB")).astype(int)
cx, cy, h = map(int, a[2:5])
x0p, x0v, x1p, x1v, y0p, y0v, y1p, y1v = map(float, a[5:13])
mode = a[13] if len(a) > 13 else "dark"
w = img[cy-h:cy+h, cx-h:cx+h]
if mode == "red":
    m = (w[..., 0] > 150) & (w[..., 1] < 120)
else:
    m = w.max(axis=2) < 120
ys, xs = np.nonzero(m)
X = xs.mean() + cx - h; Y = ys.mean() + cy - h
print(f"n={len(ys)} bbox_y=({ys.min()+cy-h},{ys.max()+cy-h}) px=({X:.1f},{Y:.1f}) "
      f"x={x0v+(X-x0p)*(x1v-x0v)/(x1p-x0p):.4f} y={y0v+(Y-y0p)*(y1v-y0v)/(y1p-y0p):.4f}")
