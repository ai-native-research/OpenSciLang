"""Read the attached interval means without the source PDFs, NetCDF or NumPy.
Use --svg NEW.svg to recreate the figure. dainuofei, CC BY 4.0.
"""
import argparse
import csv
from pathlib import Path

from layers import check, quad

SECTORS = ("Africa", "Pacific", "Union")
MODELS = ("S10", "F10V1", "F10V2")


def read_rows(path):
    result = {name: [] for name in SECTORS}
    with path.open(encoding="ascii") as src:
        for row in csv.DictReader(src):
            name = row.pop("sector")
            r = {k: float(v) for k, v in row.items()}
            for model, b in zip(MODELS, (.4, 1., .8)):
                predicted = r["thermal_pct"] + b*r["B"] + (1-b)*r["U"]
                check(abs(predicted-r[model+"_pct"]) < 2e-12, "per-layer consistency")
            result[name].append(r)
    for rows in result.values():
        check(len(rows) == 7 and rows[0]["h0_km"] == 0 and rows[-1]["h1_km"] == 891,
              "region coverage")
        for j, r in enumerate(rows):
            check(r["h0_km"] < r["h1_km"] and (j == 0 or rows[j-1]["h1_km"] == r["h0_km"]),
                  "gaps or overlaps")
    return result


def average(rows, h, model):
    check(0 < h <= 891, "outside window")
    num = den = 0.
    for r in rows:
        if r["h0_km"] >= h:
            break
        w = quad(r["h0_km"], min(r["h1_km"], h))*r["area_over_globe"]
        den += w
        num += w*r[model+"_pct"]
    return num/den, den


def values(table, h, model):
    (a, u), (p, v), (both, total) = [average(table[s], h, model) for s in SECTORS]
    check(abs((u+v)/total-1) < 2e-11 and abs((a*u+p*v)/(u+v)-both) < 1e-11,
          "two-sector reconstruction")
    return a, p, both


def zeros(rows, model):
    result = []
    for r in rows:
        left, right = max(1., r["h0_km"]), r["h1_km"]
        sign = average(rows, left, model)[0]
        if sign*average(rows, right, model)[0] > 0:
            continue
        for _ in range(45):
            mid = (left+right)/2
            if sign*average(rows, mid, model)[0] > 0:
                left = mid
            else:
                right = mid
        result.append(round(right, 5))
    return result


def svg(table):
    ink, gray, grid = "#122f3f", "#485d70", "#d3dfe3"
    colors = ("#1662a6", "#ac4808", "#253845")
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="566" viewBox="0 0 1200 566">',
           '<title>TX2011 的两个模型，分区和合区的净密度异常</title>',
           '<desc>窗顶在 480 km 时，两种模型都给非洲负值、太平洋正值，合区一负一正。</desc>',
           '<rect width="1200" height="566" fill="white"/>',
           '<g font-family="Arial, PingFang SC, Microsoft YaHei, Noto Sans CJK SC, sans-serif">']

    def label(x, y, caption, size=18, color=ink, anchor="start", weight=400):
        out.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" '
                   f'fill="{color}" text-anchor="{anchor}">{caption}</text>')

    def line(a, b, c, d, color, width=1, dash="none"):
        out.append(f'<line x1="{a}" y1="{b}" x2="{c}" y2="{d}" stroke="{color}" '
                   f'stroke-width="{width}" stroke-dasharray="{dash}"/>')

    label(36, 42, "同一高度窗内，两区可异号", 28, weight=700)
    label(36, 78, "从核幔边界累积的净密度异常（%）", 19, gray)
    for i, name in enumerate(("非洲", "太平洋", "合区")):
        x = 736+151*i
        line(x, 49, x+42, 49, colors[i], 4, "8 5" if i == 2 else "none")
        label(x+51, 56, name, 20)
    for panel, model in enumerate(MODELS[1:]):
        x0 = 92+575*panel
        width = 473
        def x(h, origin=x0, span=width):
            return round(origin+span*(h-350)/(891-350), 2)

        def y(v):
            return round(271-765*v, 2)

        label(x0, 121, model, 23, weight=700)
        combined = values(table, 480, model)[2]
        label(x0+width, 121, f"480 km 合区 {combined:+.4f}%", 18, anchor="end")
        for v in (.1, 0, -.1, -.2):
            line(x0, y(v), x0+width, y(v), gray if not v else grid, 1.6 if not v else 1)
            label(x0-12, y(v)+6, f"{v:+.1f}" if v else "0", 17, gray, "end")
        for h in (350, 480, 600, 750, 891):
            line(x(h), y(.16), x(h), y(-.24), gray if h == 480 else grid, 1, "5 5")
            label(x(h), 482, str(h), 18, ink if h == 480 else gray, "middle", 700 if h == 480 else 400)
        heights = sorted({*range(350, 891, 4), 891, 480, 390.5, 540.5, 690.5, 840.5})
        by_height = [values(table, h, model) for h in heights]
        for j, color in enumerate(colors):
            points = " ".join(f"{x(h)},{y(v[j])}" for h, v in zip(heights, by_height))
            dash = "8 5" if j == 2 else "none"
            out.append(f'<polyline points="{points}" fill="none" stroke="{color}" '
                       f'stroke-width="3.4" stroke-linejoin="round" stroke-dasharray="{dash}"/>')
            out.append(f'<circle cx="{x(480)}" cy="{y(values(table, 480, model)[j])}" '
                       f'r="5" fill="{color}" stroke="white" stroke-width="1.6"/>')
    label(600, 520, "窗顶距核幔边界的高度（km）", 19, ink, "middle")
    label(600, 550, "TX2011 逐层取 −0.65% 等值线，按 PREM 参考质量加权。仅示模型计算。", 17, gray, "middle")
    return "\n".join(out+["</g>", "</svg>", ""])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--svg", type=Path, help="write to a new SVG path")
    ap.add_argument("--height", default=480., type=float, help="extra window height in km")
    args = ap.parse_args()
    table = read_rows(Path(__file__).with_name("intervals.csv"))
    print("Window km, model, Africa %, Pacific %, Union %")
    for model in MODELS:
        for h in sorted({191, 350, 391, args.height, 2000/3, 891}):
            print(f"{h:8.3f} {model:5}", *(f"{v:+.7f}" for v in values(table, h, model)))
        print("Zero heights in km:", *(zeros(table[name], model) for name in SECTORS))
    if args.svg:
        with args.svg.open("x", encoding="utf-8", newline="\n") as out:
            out.write(svg(table))
