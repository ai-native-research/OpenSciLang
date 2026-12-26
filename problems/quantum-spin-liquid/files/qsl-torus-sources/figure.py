"""Morita et al. arXiv:1410.7557v1 and v2, Fig. 6(b). Distances only, never digitize energies.
Python >=3.10 + Poppler pdftocairo. dainuofei, OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
import re
import subprocess
from pathlib import Path
from xml.etree import ElementTree

from audit import read, require
from pdf_check import extract, match


def check(path):
    text = extract(path)
    version = match(r"1410\.7557v([12])\b", text[1])[1]
    page, bottom = {"1": (9, 267), "2": (10, 617)}[version]
    match(r"Fig\. 6\..*\(b\) L = 6", text[page])
    match(r"0\.3 0\.4 0\.5 0\.6 0\.7 0\.8", text[page])
    print(f"Mor v{version} p.{page}")
    svg = subprocess.check_output(
        ["pdftocairo", "-svg", "-f", str(page), "-l", str(page), str(path.resolve()), "-"],
        cwd=Path.cwd(),
        timeout=90,
    )
    # Page points, origin bottom left. Select the bottom right axes in v1,
    # top right in v2. These windows are specific to this pair of PDFs.
    colors = {"100%,0%,0%": "A1", "0%,100%,0%": "B1", "0%,0%,100%": "X-B2"}
    x_ticks, y_ticks = set(), set()
    symbols = []
    for obj in ElementTree.fromstring(svg).iter():
        d = obj.attrib.get("d", "").split()
        if len(d) < 6 or d[0] != "M" or d[3] != "L":
            continue
        transform = re.sub(r"[\s,]+", ",", obj.get("transform", ""))
        if transform != "matrix(0.1,0,0,-0.1,0,792)":
            continue
        x, y, u, v = [float(d[k]) / 10 for k in (1, 2, 4, 5)]
        if not (340 < x < 468 and bottom < y < bottom + 87):
            continue
        # Older Cairo versions use style=...stroke:rgb(...) instead of stroke=...
        color = re.search(
            r"rgb\((.*?)\)", obj.get("stroke", obj.get("style", "")).replace(" ", "")
        )
        if not color:
            continue
        rgb = color[1]
        if rgb == "0%,0%,0%":
            if x == u and 1.5 < v - y < 1.7 and y < bottom + 1:
                x_ticks.add(x)
            if y == v and 1.5 < u - x < 1.7 and x < 342:
                y_ticks.add(y)
        elif rgb in colors and len(d) == 6 and (x, y) == (u, v):
            symbols.append((x, y, colors[rgb]))
    require(len(x_ticks) == 6 and len(y_ticks) == 7, "axis ticks, check Poppler version")
    xs, ys = sorted(x_ticks), sorted(y_ticks)

    def position(ticks, fraction):
        return ticks[0] + fraction * (ticks[-1] - ticks[0])

    residual = max(
        abs(position(ticks, i / (len(ticks) - 1)) - t)
        for ticks in (xs, ys)
        for i, t in enumerate(ticks)
    )
    require(residual < 0.05, "tick nonlinearity")
    print(f"frame (pt): x={xs[0]:.4f}..{xs[-1]:.4f} y={ys[0]:.4f}..{ys[-1]:.4f}")
    print(f"maximum tick residual: {residual:.4f} pt")
    # Project the single *text* mVMC value onto the vertical axis. Endpoint
    # labels -0.58 and -0.46, and color mapping, were checked visually.
    number = read()[6, 60]["Mor/mVMC"].value
    target = position(ys, (float(number) + 0.58) / 0.12)
    distances = {}
    for g in range(30, 71, 5):
        x = position(xs, (g - 30) / 50)
        marks = [(y, c) for x0, y, c in symbols if abs(x0 - x) < 0.05]
        require(len(marks) == 3 and len({c for y, c in marks}) == 3, f"markers at {g}")
        y, c = min(marks)
        distances[g] = abs(y - target)
        separation = sorted(marks)[1][0] - y
        print(
            f"g={g / 100:.2f}, lowest plotted centre {c}, distance {distances[g]:.4f} pt, "
            f"next centre {separation:.4f} pt above it"
        )
    order = sorted(distances, key=distances.get)
    require(order[:2] == [50, 65], "nearest two of nine common abscissae")
    require(distances[50] < 0.02 and abs(distances[60] - 8.22) < 0.02, "marker check")
    require(distances[50] + 2 < distances[60] - 2, "0.50 vs 0.60 at 2 pt")
    require(distances[50] + 0.5 < distances[65] - 0.5, "all nine at 0.5 pt")
    require(distances[50] + 2 >= distances[65] - 2, "2 pt cannot separate all nine")
    print("OK")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    check(parser.parse_args().pdf)
