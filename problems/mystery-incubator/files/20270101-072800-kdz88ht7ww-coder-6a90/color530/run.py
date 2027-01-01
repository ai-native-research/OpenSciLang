# SPDX-License-Identifier: CC-BY-4.0
"""Physical color comparison adapted from test528/imaging and round 529."""
import csv
import sys
from itertools import product
from runpy import run_path

import numpy as np
from PIL import Image

sys.dont_write_bytecode = True
sys.path.insert(0, "../test528")
import imaging

score = run_path("../early529/early.py")["score"]
primary = run_path("../primary529/run.py")
unit, pairs = primary["unit"], primary["PAIRS"]
groups = {"A": sorted(set(range(3, 31)) - set(range(10, 15))),
          "B": range(35, 55)}


def color_maps(path):
    with Image.open(path) as im:
        w, h = im.size
        x, y = round(w*.1), round(h*.1)
        pixels = np.asarray(im.crop((x, y, w-x, h-y)).convert("RGB"))
    out = np.full((4, 16, 16), np.nan)
    rows, cols = [np.linspace(0, n, 17, dtype=int) for n in pixels.shape[:2]]
    for i, (a, b) in enumerate(zip(rows, rows[1:])):
        for j, (c, d) in enumerate(zip(cols, cols[1:])):
            r, g, blue = pixels[a:b, c:d].reshape(-1, 3).astype(np.int16).T
            green = (g > r) & (g > blue + 10)
            out[0, i, j] = green.mean()
            total = r + g + blue
            for k, threshold in enumerate((130, 180), 1):
                sample = (r-g)[~green & (total > 3*threshold)]
                if sample.size:
                    out[k, i, j] = np.median(sample)
    return out


def cohort(group, leaves):
    data, inventory = imaging.extract(group == "A")
    missing = [item for item in inventory if item["status"] != "ok"]
    if missing:
        raise ValueError(missing)
    common = np.isfinite(data[:, :, :, 1:3]).all(axis=(0, 3))
    colors = [imaging.detail(np.where(common, a[:, :, 2], np.nan)) for a in data]
    greens = [imaging.detail(a[:, :, 0]) for a in data]
    for i, k, pair, d in product(leaves, range(2), pairs, (1, 2)):
        s, t = map("YD".index, pair)
        step = d if k == 0 else -d
        target, reverse = colors[t][i, k], colors[t][i, 1-k]
        facing, other = greens[s][i-step, 1-k], greens[s][i+step, 1-k]
        values = score(target, reverse, facing, other)
        # Cross-check E by projecting the target as in primary529.
        mirror = np.fliplr(reverse)
        valid = np.isfinite(target) & np.isfinite(mirror)
        T, R = unit(target, valid), unit(mirror, valid)
        V = (unit(np.fliplr(facing), valid) - unit(np.fliplr(other), valid)
             - unit(facing, valid) + unit(other, valid))
        assert abs(values[-1] + V @ (T - (T @ R)*R)) < 1e-12
        yield (group, i, "rv"[k], pair, d, *values)


def main():
    imaging.maps = color_maps
    rows = [row for group, leaves in groups.items() for row in cohort(group, leaves)]
    assert len(rows) == len({r[:5] for r in rows}) == 688
    assert np.isfinite([r[5:] for r in rows]).all()
    with open("scores.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow("group leaf side pair d F S rho E".split())
        writer.writerows(rows)
    print("group pair mean_delta_E min_delta_E omitted_quire")
    for group, leaves in groups.items():
        q = (np.array(leaves)-1)//8 + 1
        for pair in pairs:
            e = np.array([r[-1] for r in rows if r[0] == group and r[3] == pair])
            by_leaf = e.reshape(len(leaves), 2, 2).mean(axis=1)
            delta = by_leaf[:, 0] - by_leaf[:, 1]
            low, omit = min((delta[q != j].mean(), j) for j in np.unique(q))
            print(group, pair, f"{delta.mean():.6f}", f"{low:.6f}", omit)


if __name__ == "__main__":
    main()
