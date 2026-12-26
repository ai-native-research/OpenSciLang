"""Find axis lines and tick marks in a figure PNG (dark pixels)."""
import sys
import numpy as np
from PIL import Image

img = np.asarray(Image.open(sys.argv[1]).convert("L")).astype(int)
dark = img < 100
H, W = dark.shape
# longest horizontal dark run per row -> x axis; per column -> y axis
def longest_run(v):
    best = cur = 0; end = 0
    for i, x in enumerate(v):
        cur = cur + 1 if x else 0
        if cur > best: best, end = cur, i
    return best, end - best + 1, end
rows = [(longest_run(dark[r]), r) for r in range(H)]
rows.sort(reverse=True)
print("x-axis candidates (len,start,end,row):", [(a[0], a[1], a[2], r) for a, r in rows[:4]])
cols = [(longest_run(dark[:, c]), c) for c in range(W)]
cols.sort(reverse=True)
print("y-axis candidates (len,start,end,col):", [(a[0], a[1], a[2], c) for a, c in cols[:4]])
xr = rows[0][1]; yc = cols[0][1]
# ticks: short dark runs just outside/inside the axis line
# ticks on y axis: rows where pixels left of yc (yc-25..yc-3) are dark
ys = [r for r in range(H) if dark[r, yc+4:yc+20].sum() >= 14]
xs = [c for c in range(W) if dark[xr-20:xr-4, c].sum() >= 14]
def groups(v):
    out = []; 
    for x in v:
        if out and x - out[-1][-1] <= 2: out[-1].append(x)
        else: out.append([x])
    return [round(sum(g)/len(g), 1) for g in out]
print("y ticks (rows):", groups(ys))
print("x ticks (cols):", groups(xs))
