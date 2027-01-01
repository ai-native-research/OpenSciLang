# SPDX-License-Identifier: CC-BY-4.0
"""Round 529 physical imaging audit. Run here. Derived scores CC BY 4.0.
Uses OpenSciLang round 528 imaging.extract and imaging.detail.
"""
import csv
import sys
from itertools import product

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, "../test528")
from imaging import detail, extract

pairs = ("YY", "DY", "YD", "DD")
channels = {"green": 0, "dark": 3}


def score(t, reverse, facing, other):
    r = np.fliplr(reverse)
    keep = np.isfinite(t) & np.isfinite(r)
    n = int(keep.sum())
    if n < 2:
        raise ValueError("Insufficient common cells")

    def unit(grid):
        x = grid[keep]
        x -= x.mean()
        length = np.linalg.norm(x)
        if not np.isfinite(length) or length == 0:
            raise ValueError("Invalid or constant detail")
        return x / length

    T, R = unit(t), unit(r)
    V = unit(np.fliplr(facing)) - unit(np.fliplr(other)) - unit(facing) + unit(other)
    F, S, rho = -V @ T, -V @ R, T @ R
    resid = F - rho * S
    perpendicular = T - rho * R
    if not (abs(rho) <= 1 + 1e-12 and abs(perpendicular @ R) < 1e-12
            and abs(resid + V @ perpendicular) < 1e-12):
        raise ArithmeticError("Projection check failed")
    return (F, S, rho, resid), n


def main():
    raw, inventory = extract(False)
    if len(inventory) != 96 or any(x["status"] != "ok" for x in inventory):
        raise ValueError([x for x in inventory if x["status"] != "ok"])
    common = np.isfinite(raw[:, :, :, 1:3]).all(axis=(0, 3))
    light = [detail(np.where(common, a[:, :, 2], np.nan)) for a in raw]
    color = {mask: [detail(a[:, :, ch]) for a in raw] for mask, ch in channels.items()}
    results, counts = {}, []
    for i, k, pair, d, mask in product(range(35, 55), range(2), pairs, (1, 2), channels):
        y = light["YD".index(pair[1])]
        x = color[mask]["YD".index(pair[0])]
        step = d if k == 0 else -d
        key = i, "rv"[k], pair, d, mask
        results[key], n = score(y[i, k], y[i, 1-k], x[i-step, 1-k], x[i+step, 1-k])
        counts.append(n)
    if len(results) != 640 or not np.isfinite(list(results.values())).all():
        raise ValueError("Incomplete results")
    with open("scores.csv", "w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow("i side pair d mask F S rho resid".split())
        writer.writerows(key + values for key, values in results.items())
    print(f"96 images, {len(results)} valid rows, {min(counts)}-{max(counts)} cells")
    print("mask pair distance F S rho resid")
    for mask, pair in product(channels, pairs):
        a, b = [np.mean([[results[i, side, pair, d, mask] for side in "rv"]
                         for i in range(35, 55)], axis=1) for d in (1, 2)]
        for label, values in zip(("1", "2", "1-2"), (a, b, a-b)):
            print(mask, pair, label, *(f"{v:.6f}" for v in values.mean(axis=0)))


if __name__ == "__main__":
    main()
