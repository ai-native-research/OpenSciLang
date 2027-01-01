# SPDX-License-Identifier: CC-BY-4.0
"""Early-leaf physical imaging diagnostic. Run from early529."""
import csv
import sys
from itertools import product

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, "../test528")
from imaging import detail, extract


def score(t, r, facing, nonfacing):
    r = r[:, ::-1]
    valid = np.isfinite(t) & np.isfinite(r)
    if valid.sum() < 2:
        raise ValueError("insufficient common light")

    def unit(a, name):
        x = a[valid]
        if not np.isfinite(x).all():
            raise ValueError("missing " + name)
        if np.ptp(x) == 0:
            raise ValueError("constant " + name)
        x = x - x.mean()
        return x / np.linalg.norm(x)

    T = unit(t, "target")
    R = unit(r, "reverse")
    V = (unit(facing[:, ::-1], "mirrored facing")
         - unit(nonfacing[:, ::-1], "mirrored nonfacing")
         - unit(facing, "direct facing")
         + unit(nonfacing, "direct nonfacing"))
    F, S, rho = -np.dot(V, T), -np.dot(V, R), np.dot(T, R)
    return F, S, rho, F - rho * S


def main():
    data, inventory = extract(True)
    missing = [item for item in inventory if item["status"] != "ok"]
    for item in missing:
        print(item)
    common = np.isfinite(data[:, :, :, 1:3]).all(axis=(0, 3))
    light = np.where(common, data[:, :, :, 2], np.nan)
    lights = [detail(a) for a in light]
    masks = {name: [detail(a) for a in data[:, :, :, ch]]
             for name, ch in (("green", 0), ("dark", 3))}
    centers = sorted(set(range(3, 31)) - set(range(10, 15)))
    bad = count = 0
    with open("scores.csv", "w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow("i,side,pair,d,mask,F,S,rho,resid".split(","))
        for i, k, pair, d, mask in product(
                centers, range(2), ("YY", "DY", "YD", "DD"), (1, 2), masks):
            key = (i, "rv"[k], pair, d, mask)
            x = masks[mask]["YD".index(pair[0])]
            y = lights["YD".index(pair[1])]
            step = d if k == 0 else -d
            try:
                values = score(y[i, k], y[i, 1-k],
                               x[i-step, 1-k], x[i+step, 1-k])
            except ValueError as error:
                print(key, error)
                bad += 1
                values = ("undefined",) * 4
            writer.writerow(key + values)
            count += 1
    print(f"{len(missing)}/{len(inventory)} missing images, {bad}/{count} undefined rows")


if __name__ == "__main__":
    main()
