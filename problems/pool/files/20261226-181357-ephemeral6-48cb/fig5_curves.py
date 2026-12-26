"""Read Fig.5 fitted curves by colour and back out the implied lambda_es_dry = y - Sr/(A*Sr+B).
Axis calibration from tick detection: x 0->245.5 px, 1->1816 px; y 0->1349 px, 5->85.5 px."""
import sys
import numpy as np
from PIL import Image
img = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
R, G, B = img[..., 0], img[..., 1], img[..., 2]
masks = {
    "Sample A (red)":   ((R > 170) & (G < 90) & (B < 90), 0.25, 0.05),
    "Silica (green)":   ((G > 150) & (R < 120) & (B < 120), 0.20, 0.07),
    "Quartzite (blue)": ((B > 150) & (R < 90) & (G < 90), 0.24, 0.09),
    "PS14-H (black)":   ((R < 60) & (G < 60) & (B < 60), 0.25, 0.12),
}
px = lambda s: 245.5 + s * 1570.5
val = lambda row: (1349 - row) / (1349 - 85.5) * 5
for name, (m, A, Bp) in masks.items():
    out = []
    for s in (0.30, 0.55, 0.60, 0.70, 0.85, 0.95):   # columns away from most markers
        c = int(round(px(s)))
        rows = np.nonzero(m[90:1340, c])[0] + 90
        if name.startswith("PS14"):               # black: take the curve band near expected height
            rows = rows[(rows > 300) & (rows < 1100)]
        if len(rows) == 0: continue
        # curves are ~4 px thick; group contiguous runs and keep the thinnest run (curve, not marker)
        groups = np.split(rows, np.nonzero(np.diff(rows) > 2)[0] + 1)
        g = min(groups, key=len) if len(groups) > 1 else groups[0]
        y = val(g.mean())
        out.append((s, round(y, 3), round(y - s / (A * s + Bp), 3), len(groups)))
    print(name, out)
