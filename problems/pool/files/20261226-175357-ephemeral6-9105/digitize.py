"""Digitise open markers on a simple x-y line plot (grayscale PNG).

Usage: python digitize.py IMAGE "xlabels" "ylabels" "x_targets"
  xlabels / ylabels: comma lists of tick label values, low to high (in pixel order).
  x_targets: comma list of data-x values at which a marker is expected.
Prints the y value of the marker centre at each x target.

Method: the x axis is the longest dark row, the y axis the longest dark column
in the left half. Ticks are dark runs just inside the axes. At the marker's
column the open marker gives two dark runs (top and bottom of the ring) with a
white interior; the centre is their midpoint.
"""
import sys
import numpy as np
from PIL import Image


def runs(mask):
    out, start = [], None
    for i, v in enumerate(mask):
        if v and start is None:
            start = i
        if not v and start is not None:
            out.append((start, i - 1)); start = None
    if start is not None:
        out.append((start, len(mask) - 1))
    return out


def axes(img):
    dark = img < 110
    rows = dark.sum(axis=1)
    xrow = int(np.argmax(rows[len(rows) // 2:])) + len(rows) // 2
    # bottom edge of the axis line
    while dark[xrow + 1].sum() > 0.5 * rows[xrow]:
        xrow += 1
    cols = dark[: xrow].sum(axis=0)
    half = img.shape[1] // 2
    ycol = int(np.argmax(cols[:half]))
    while dark[: xrow, ycol + 1].sum() > 0.5 * cols[ycol]:
        ycol += 1
    return dark, xrow, ycol


def ticks(dark, xrow, ycol):
    # x ticks: dark runs in the row a few px above the x axis line top
    top = xrow
    while dark[top - 1, ycol + 50:].sum() > 0.5 * dark[xrow, ycol + 50:].sum():
        top -= 1
    r = dark[top - 6, ycol + 15:]
    xt = [(a + b) / 2 + ycol + 15 for a, b in runs(r) if b - a < 30]
    c = dark[: top - 15, ycol + 6]
    yt = [(a + b) / 2 for a, b in runs(c) if b - a < 30]
    return xt, yt


def main():
    path, xl, yl, xs = sys.argv[1:5]
    xl = [float(v) for v in xl.split(',')]
    yl = [float(v) for v in yl.split(',')]
    xs = [float(v) for v in xs.split(',')]
    img = np.asarray(Image.open(path).convert('L'), dtype=float)
    dark, xrow, ycol = axes(img)
    xt, yt = ticks(dark, xrow, ycol)
    # y ticks found top to bottom; the lowest label sits on the x axis itself
    yt_pix = sorted(yt)[::-1]  # bottom to top
    if len(yt_pix) == len(yl) - 1:
        yt_pix = [xrow] + yt_pix
    xt_pix = sorted(xt)
    if len(xt_pix) == len(xl) - 1:
        xt_pix = [ycol] + xt_pix
    print("# xticks", [round(v) for v in xt_pix], "yticks", [round(v) for v in yt_pix])
    if len(xt_pix) == len(xl) + 1:  # trailing tick at the end of the axis line without label
        xt_pix = xt_pix[:-1]
    assert len(xt_pix) == len(xl), (xt_pix, xl)
    assert len(yt_pix) == len(yl), (yt_pix, yl)
    ax = np.polyfit(xl, xt_pix, 1)
    ay = np.polyfit(yl, yt_pix, 1)
    resx = np.array(xt_pix) - np.polyval(ax, xl)
    resy = np.array(yt_pix) - np.polyval(ay, yl)
    print(f"# axes row={xrow} col={ycol}; tick fit residual max x={abs(resx).max():.2f}px y={abs(resy).max():.2f}px")
    print(f"# px per y unit = {ay[0]:.1f}")
    for x in xs:
        px = int(round(np.polyval(ax, x)))
        best = None
        for dx in range(-25, 26):  # search columns near the expected one
            col = dark[: xrow - 10, px + dx]
            rr = [r for r in runs(col) if r[1] - r[0] >= 3]
            # pairs of runs separated by a white gap of plausible marker size
            for i in range(len(rr) - 1):
                gap = rr[i + 1][0] - rr[i][1]
                t1 = rr[i][1] - rr[i][0]; t2 = rr[i + 1][1] - rr[i + 1][0]
                if 20 <= gap <= 70 and 3 <= t1 <= 20 and 3 <= t2 <= 20 and rr[i][0] > yt_pix[-1] + 15:
                    size = rr[i + 1][1] - rr[i][0]  # vertical chord; maximal at the centre column
                    if best is None or size > best[0]:
                        best = (size, (rr[i][0] + rr[i + 1][1]) / 2, px + dx)
        if best is None:
            print(f"x={x}: no marker found"); continue
        yc = best[1]
        yv = (yc - ay[1]) / ay[0]
        print(f"x={x}: marker centre px=({best[2]},{yc:.1f}) -> y={yv:.4f}")


if __name__ == '__main__':
    main()
