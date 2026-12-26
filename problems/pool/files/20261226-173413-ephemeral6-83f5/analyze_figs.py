"""Second stage: calibrate and read curves. Usage: python -I analyze_figs.py g005.png g006.png"""
import sys
import numpy as np
from PIL import Image

def load(p):
    a = np.asarray(Image.open(p).convert("RGB")).astype(int)
    return a[..., 0], a[..., 1], a[..., 2]

def groups(idx):
    out, cur = [], []
    for v in idx:
        if cur and v == cur[-1] + 1: cur.append(v)
        else:
            if cur: out.append(float(np.mean(cur)))
            cur = [v]
    if cur: out.append(float(np.mean(cur)))
    return out

# ---- Fig 6 calibration (grid lines detected by digitize_curves.py) ----
r, g, b = load(sys.argv[2])
blue = (b > 150) & (r < 140) & (g < 140)
# 6a: y rows 291->2.2, 557->2.0, 823->1.8 km/s ; x cols 424.5->20 ... 1403.5->80 kHz
ya = np.polyfit([291, 557, 823], [2.2, 2.0, 1.8], 1)
xa = np.polyfit([424.5, 752, 1076, 1403.5], [20, 40, 60, 80], 1)
# 6b: rows 291->15, 553.5->10, 816.5->5, 1078.5->0 cm ; cols 2187->20 ... 3672->100 kHz
yb = np.polyfit([291, 553.5, 816.5, 1078.5], [15, 10, 5, 0], 1)
xb = np.polyfit([2187, 2559.5, 2929.5, 3299.5, 3672], [20, 40, 60, 80, 100], 1)
print("6a: lines at y=395.5,635.5,876.5 ->", [round(np.polyval(ya, y), 4) for y in (395.5, 635.5, 876.5)], "km/s")
# FE diamonds in 6a: find blue blobs near x of 15, 30, 65 kHz: take columns at those x, find the
# vertical extent of the diamond (widest rows) -> centre
for fk in (15, 30, 65):
    xc = int(round((fk - xa[1]) / xa[0]))
    band = blue[:, xc - 25:xc + 26].sum(axis=1)
    wide = np.where(band > 35)[0]          # diamond rows are wide, error bar is ~3 px
    wide = wide[(wide > 30) & (wide < 1000)]
    yc = (wide.min() + wide.max()) / 2
    bar = np.where(blue[:, xc - 2:xc + 3].sum(axis=1) > 0)[0]
    bar = bar[(bar > 30) & (bar < 900)]
    print(f"6a FE {fk} kHz: centre {np.polyval(ya, yc):.3f} km/s, bar {np.polyval(ya, bar.max()):.3f}-{np.polyval(ya, bar.min()):.3f}")
# 6b solid curve: at given frequencies, blue pixels in the column; the solid curve is the middle of the 3
print("6b solid-curve reading (f kHz, lambda cm, lambda*f km/s):")
for fk in (12, 20, 25, 40, 50, 70, 80, 90):
    xc = int(round((fk - xb[1]) / xb[0]))
    ys = groups(np.where(blue[30:1075, xc])[0] + 30)
    vals = [np.polyval(yb, y) for y in ys]
    print(fk, [round(v, 2) for v in vals], [round(v * fk / 100, 3) for v in vals])

# ---- Fig 5a ----
r, g, b = load(sys.argv[1])
H, W = r.shape
gray = (abs(r - g) < 20) & (abs(g - b) < 20) & (r < 170)
sub = gray[110:1320, 230:1780]
rows = groups(np.where(sub.mean(axis=1) > 0.45)[0] + 110)
cols = groups(np.where(sub.mean(axis=0) > 0.45)[0] + 230)
print("5a rows", [round(v, 1) for v in rows])
print("5a cols", [round(v, 1) for v in cols])
