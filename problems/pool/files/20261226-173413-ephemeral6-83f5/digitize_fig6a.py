"""Digitize the three horizontal theory lines in Fig. 6a (SS0 wavespeed) of
Shevtsov et al., Actuators 8(3):64 (2019).

Usage: python -I digitize_fig6a.py PATH_TO_g006.png
Calibration: horizontal black grid lines of panel (a) at 2.2, 2.0, 1.8 km/s.
Blue theory lines: rows with many blue pixels in the line-only band of panel (a).
"""
import sys
import numpy as np
from PIL import Image

img = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
H, W, _ = img.shape
r, g, b = img[..., 0], img[..., 1], img[..., 2]
dark = (r < 80) & (g < 80) & (b < 80)
blue = (b > 150) & (r < 140) & (g < 140)

# panel (a) occupies roughly the left 47% of the image; use an x band away from
# the axis labels, the FE markers (x~15,30,65 kHz) and the legend box.
x0, x1 = int(0.20 * W / 2.0), int(0.95 * W / 2.0)
# columns between 80 and 100 kHz (right side) avoid FE markers; legend is low-right
cols = np.arange(int(W * 0.30), int(W * 0.45))

def rows_with(mask, cols, frac):
    cnt = mask[:, cols].sum(axis=1)
    rows = np.where(cnt > frac * len(cols))[0]
    # group consecutive rows
    groups, cur = [], [rows[0]] if len(rows) else []
    for y in rows[1:]:
        if y == cur[-1] + 1:
            cur.append(y)
        else:
            groups.append(cur); cur = [y]
    if cur:
        groups.append(cur)
    return [(np.mean(gp), len(gp)) for gp in groups]

grid = rows_with(dark, cols, 0.9)
print("dark full-width rows (y, thickness):", [(round(y, 1), n) for y, n in grid])
bl_solid = rows_with(blue, cols, 0.9)
bl_any = rows_with(blue, cols, 0.25)
print("blue rows >=90% filled:", [(round(y, 1), n) for y, n in bl_solid])
print("blue rows >=25% filled (dashed/dotted):", [(round(y, 1), n) for y, n in bl_any])
