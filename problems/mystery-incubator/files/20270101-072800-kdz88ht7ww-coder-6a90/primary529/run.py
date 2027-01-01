# SPDX-License-Identifier: CC-BY-4.0
"""Round 529 physical image comparison using OpenSciLang round 528 imaging."""
import csv
import os
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent / ".." / "test528"))
from imaging import extract, detail

PAIRS = ("YY", "DY", "YD", "DD")
MASKS = {"green": 0, "dark": 3}


def unit(grid, valid):
    x = grid[valid]
    if x.size < 2 or not np.isfinite(x).all() or np.ptp(x) == 0:
        raise ValueError("Insufficient, missing or constant cells")
    x = x - x.mean()
    return x / np.linalg.norm(x)


def main():
    os.chdir(Path(__file__).resolve().parent)
    data, inventory = extract(False)
    assert len(inventory) == 96 and all(item["status"] == "ok" for item in inventory)
    common = np.isfinite(data[..., 1:3, :, :]).all(axis=(0, 3))
    lights = np.stack([detail(np.where(common, a[..., 2, :, :], np.nan)) for a in data])
    sources = {m: np.stack([detail(a[..., c, :, :]) for a in data])
               for m, c in MASKS.items()}
    rows, counts = [], []
    for i in range(35, 55):
        for k, side in enumerate("rv"):
            for pair in PAIRS:
                color, light = map("YD".index, pair)
                t = lights[light, i, k]
                r = np.fliplr(lights[light, i, 1-k])
                valid = np.isfinite(t) & np.isfinite(r)
                counts.append(valid.sum())
                T, R = unit(t, valid), unit(r, valid)
                rho = T @ R
                perpendicular = T - rho * R
                assert abs(perpendicular @ R) < 1e-12
                for d in (1, 2):
                    step = d if side == "r" else -d
                    for mask, grids in sources.items():
                        facing = grids[color, i-step, 1-k]
                        other = grids[color, i+step, 1-k]
                        V = (unit(np.fliplr(facing), valid) - unit(np.fliplr(other), valid)
                             - unit(facing, valid) + unit(other, valid))
                        F, S = -(V @ T), -(V @ R)
                        resid = F - rho * S
                        assert abs(resid + V @ perpendicular) < 1e-12
                        rows.append((i, side, pair, d, mask, F, S, rho, resid))
    assert len(rows) == len({row[:5] for row in rows}) == 640
    assert np.isfinite([row[5:] for row in rows]).all()
    with open("scores.csv", "w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out)
        writer.writerow("i side pair d mask F S rho resid".split())
        writer.writerows(rows)
    print(len(rows), "valid rows, cells", min(counts), "to", max(counts))
    print("mask pair distance F S rho resid")
    for mask in MASKS:
        for pair in PAIRS:
            values = np.array([row[5:] for row in rows if row[4] == mask and row[2] == pair])
            # Within each leaf, average recto and verso separately at each distance.
            a, b = values.reshape(20, 2, 2, 4).mean(axis=1).mean(axis=0)
            for label, scores in (("1", a), ("2", b), ("1-2", a-b)):
                print(mask, pair, label, *(f"{x:.6f}" for x in scores))


if __name__ == "__main__":
    main()
