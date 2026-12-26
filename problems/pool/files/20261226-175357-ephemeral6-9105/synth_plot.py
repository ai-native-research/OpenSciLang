"""Make a synthetic plot with open circles at known data points (control for digitize.py).
Usage: python synth_plot.py OUT.png
Axes: x 2..12 (ticks every 2), y 0..0.20 (ticks every 0.04); markers at
(3.5,0.1234), (7.0,0.1500), (10.0,0.0420).
"""
import sys
from PIL import Image, ImageDraw

W, H = 2400, 1700
x0, x1, y0, y1 = 300, 2200, 1450, 200   # pixel positions of x=2,12 and y=0,0.20
img = Image.new('L', (W, H), 255)
d = ImageDraw.Draw(img)
fx = lambda x: x0 + (x - 2) / 10 * (x1 - x0)
fy = lambda y: y0 + y / 0.20 * (y1 - y0)
d.line([(x0, y0), (x1 + 20, y0)], fill=0, width=8)   # x axis
d.line([(x0, y0), (x0, y1 - 10)], fill=0, width=8)   # y axis
for k in range(1, 6):
    xx = fx(2 + 2 * k); d.line([(xx, y0), (xx, y0 - 25)], fill=0, width=6)
    yy = fy(0.04 * k); d.line([(x0, yy), (x0 + 25, yy)], fill=0, width=6)
pts = [(3.5, 0.1234), (7.0, 0.1500), (10.0, 0.0420)]
for a, b in zip(pts, pts[1:]):
    d.line([(fx(a[0]), fy(a[1])), (fx(b[0]), fy(b[1]))], fill=0, width=7)
for x, y in pts:
    cx, cy, r = fx(x), fy(y), 22
    d.ellipse([cx - r, cy - r, cx + r, cy + r], fill=255, outline=0, width=7)
img.save(sys.argv[1])
