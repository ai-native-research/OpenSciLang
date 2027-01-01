"""Run python joint.py ../art520 from the directory containing input.csv."""
import argparse
import csv
from itertools import permutations, product
from pathlib import Path

import numpy as np
from PIL import Image

GRIDS = (4, 1, 8)


def coverage(path):
    with Image.open(path) as im:
        w, h = im.size
        x, y = w // 10, h // 10
        r, g, b = np.asarray(im.convert("RGB").crop(
            (x, y, w-x, h-y)), dtype=np.int16).transpose(2, 0, 1)
    mask = (g > r) & (g > b + 10)
    return {k: np.array([tile.mean() for row in np.array_split(mask, k)
                         for tile in np.array_split(row, k, axis=1)])
            for k in GRIDS}


def center(a):
    return a - a.mean(0) - a.mean(1, keepdims=True) + a.mean()


def save(name, rows):
    with open(name, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def main(folder):
    with open("input.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 120 and all(r["block"] == "HA1" and
        r["sample"] == "nonadjacent" for r in rows)
    pages = sorted({r[s] for r in rows for s in ("early", "late")})
    features = {p: coverage(folder / (p.lstrip("f") + ".jpg")) for p in pages}
    quires = sorted({r["quire"] for r in rows})
    cells, results, draws = [], [], []
    for k in GRIDS:
        choices, sizes = {}, {}
        for q in quires:
            group = [r for r in rows if r["quire"] == q]
            # Order columns by genuine partners so the identity is observed.
            pairs = [(r["early"][:-1], r["late"][:-1]) for r in group
                     if r["genuine"] == "1" and r["orientation"] == "rv"]
            n = sizes[q] = len(pairs)
            assert len(set(i for i,j in pairs)) == len(set(j for i,j in pairs)) == n
            score = {}
            for r in group:
                a, b = r["early"], r["late"]
                assert a[-1]+b[-1] == r["orientation"]
                assert int(r["genuine"]) == int((a[:-1], b[:-1]) in pairs)
                score[a,b] = np.array([-np.mean((features[a][k]-features[b][k])**2),
                                       float(r["total"])])
            assert len(score) == len(group) == 4*n*n
            d = np.array([[(score[a+"r",b+"v"] + score[a+"v",b+"r"]
                            - score[a+"r",b+"r"] - score[a+"v",b+"v"])/2
                           for _,b in pairs] for a,_ in pairs])
            v, t = d.transpose(2,0,1)
            vc, tc = center(v), center(t)
            joint = vc*tc
            for i,j in np.ndindex(n,n):
                cells.append(dict(grid=k, quire=q, early=pairs[i][0], late=pairs[j][1],
                    genuine=int(i==j), visual=v[i,j], text=t[i,j], visual_centered=vc[i,j],
                    text_centered=tc[i,j], product=joint[i,j], contribution=joint[i,j]/12))
            m = np.stack([v,t,joint], axis=-1)
            choices[q] = np.array([m[np.arange(n),list(p)].sum(0)
                                   for p in permutations(range(n))])
        assert sum(sizes.values()) == 12
        for omit in [None]+quires:
            keep = [q for q in quires if q != omit]
            count = sum(sizes[q] for q in keep)
            values = np.array(list(product(*(choices[q] for q in keep)))).sum(1)/count
            if omit is None:
                assert len(values) == 288
                draws.extend(dict(grid=k, assignment=i, observed=int(i==0),
                    visual=v, text=t, product=p) for i,(v,t,p) in enumerate(values))
            for metric, col in zip(("visual","text","product"), values.T):
                obs = col[0]
                # Include numerical ties at the scale of this statistic.
                tol = 1e-12 * np.max(np.abs(col))
                upper = int(np.sum(col >= obs-tol))
                results.append(dict(grid=k, omitted=omit or "none", sheets=count,
                    metric=metric, mean=obs, null_mean=col.mean(), upper=upper,
                    assignments=len(col), p_upper=upper/len(col)))
    save("results.csv", results)
    save("sheets.csv", [r for r in cells if r["genuine"]])
    save("cells.csv", cells)
    save("assignments.csv", draws)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("image_dir", type=Path)
    main(parser.parse_args().image_dir)

