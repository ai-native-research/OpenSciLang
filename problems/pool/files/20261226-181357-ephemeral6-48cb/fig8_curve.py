"""Read Fig.8 red dashed curve; back out lambda_es_dry = y - Sr/(0.177 Sr + 0.175).
Calibration from tick detection: x 0->299.5, 1->1834.5 px; y 0->1352, 7->63 px.
Only columns where the red ink is a single thin run (dash, not triangle marker) are used."""
import sys
import numpy as np
from PIL import Image
img = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
A, B = float(sys.argv[2]), float(sys.argv[3])
red = (img[..., 0] > 170) & (img[..., 1] < 110) & (img[..., 2] < 110)
res = []
for c in range(320, 1820, 6):
    rows = np.nonzero(red[530:1300, c])[0] + 530
    if len(rows) == 0 or len(rows) > 9: continue          # gap or marker
    if rows.max() - rows.min() > 9: continue
    s = (c - 299.5) / 1535.0
    y = (1352 - rows.mean()) / (1352 - 63) * 7
    res.append((s, y, y - s / (A * s + B)))
r = np.array(res)
print(f"columns used={len(r)}  Sr range {r[:,0].min():.3f}-{r[:,0].max():.3f}")
print(f"implied dry: median={np.median(r[:,2]):.3f} mean={r[:,2].mean():.3f} sd={r[:,2].std():.3f} min={r[:,2].min():.3f} max={r[:,2].max():.3f}")
for lo, hi in ((0, .2), (.2, .5), (.5, .8), (.8, 1.01)):
    k = (r[:,0] >= lo) & (r[:,0] < hi)
    if k.any(): print(f"  Sr in [{lo},{hi}): mean implied dry {r[k,2].mean():.3f} (n={k.sum()})")
