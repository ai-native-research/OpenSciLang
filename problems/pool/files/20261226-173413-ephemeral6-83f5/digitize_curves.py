"""Digitize curves of Fig. 5a (A0 wavespeed, green) and Fig. 6b (SS0 wavelength, solid blue)
of Shevtsov et al., Actuators 8(3):64 (2019), plus the FE markers of Fig. 6a.

Usage: python -I digitize_curves.py g005.png g006.png
Calibration from detected grid lines (dark gray/black rows and columns).
"""
import sys
import numpy as np
from PIL import Image


def load(p):
    a = np.asarray(Image.open(p).convert("RGB")).astype(int)
    return a[..., 0], a[..., 1], a[..., 2]


def groups(idx):
    out, cur = [], []
    for v in idx:
        if cur and v == cur[-1] + 1:
            cur.append(v)
        else:
            if cur:
                out.append(float(np.mean(cur)))
            cur = [v]
    if cur:
        out.append(float(np.mean(cur)))
    return out


def gridlines(dark, xr, yr, frac=0.6):
    sub = dark[yr[0]:yr[1], xr[0]:xr[1]]
    rows = groups(np.where(sub.mean(axis=1) > frac)[0] + yr[0])
    cols = groups(np.where(sub.mean(axis=0) > frac)[0] + xr[0])
    return rows, cols


# ---------------- Fig 5a ----------------
r, g, b = load(sys.argv[1])
H, W = r.shape
dark = (r < 120) & (g < 120) & (b < 120) & (abs(r - g) < 30) & (abs(g - b) < 30)
xr, yr = (220, W // 2 - 20), (100, 1330)
rows, cols = gridlines(dark, xr, yr, 0.5)
print("Fig5a grid rows:", [round(v, 1) for v in rows])
print("Fig5a grid cols:", [round(v, 1) for v in cols])
green = (g > 150) & (r < 120) & (b > 100) & (b < 200) & (g - r > 60)
# rows: values 1.0,0.8,0.6,0.4,0.2 top->bottom; cols: 10..100 kHz
# fit linear calibrations using detected lines (interior lines only)
ry = [v for v in rows]
print("(assign manually below if counts differ)")

# ---------------- Fig 6 ----------------
r6, g6, b6 = load(sys.argv[2])
H6, W6 = r6.shape
dark6 = (r6 < 80) & (g6 < 80) & (b6 < 80)
blue6 = (b6 > 150) & (r6 < 140) & (g6 < 140)
rows_b, cols_b = gridlines(dark6, (W6 // 2 + 300, W6 - 20), (20, 1080), 0.6)
print("Fig6b grid rows:", [round(v, 1) for v in rows_b])
print("Fig6b grid cols:", [round(v, 1) for v in cols_b])
rows_a, cols_a = gridlines(dark6, (190, W6 // 2 - 50), (20, 1080), 0.6)
print("Fig6a grid rows:", [round(v, 1) for v in rows_a])
print("Fig6a grid cols:", [round(v, 1) for v in cols_a])
