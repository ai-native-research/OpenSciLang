"""Run python cross.py ZL IMAGE_DIR with density.py beside this file."""
import argparse
import csv
from fractions import Fraction
from itertools import combinations, product
from math import lcm
from pathlib import Path

import numpy as np
from PIL import Image
import density


def sheets(path):
    # rv indexes each genuine sheet once. The other orientations repeat it.
    with path.open(newline="") as f:
        rows = [(r["quire"], int(r["early"][1:-1]), int(r["late"][1:-1]))
                for r in csv.DictReader(f)
                if (r["sample"], r["block"], r["genuine"], r["orientation"])
                == ("nonadjacent", "HA1", "1", "rv")]
    assert len(rows) == len(set(rows)) == 12
    return rows


def green(path):
    with Image.open(path) as im:
        w, h = im.size
        x, y = w // 10, h // 10
        rgb = im.convert("RGB").crop((x, y, w-x, h-y))
        r, g, b = np.asarray(rgb, dtype=np.int16).transpose(2, 0, 1)
    mask = (g > r) & (g > b + 10)
    return [Fraction(int(cell.sum()), cell.size)
            for row in np.array_split(mask, 4) for cell in np.array_split(row, 4, axis=1)]


def contrasts(sheet, meta, words, images):
    q, early, late = sheet
    text, image = {}, [0]*16
    for leaf, side, sign in [(early,"r",1), (early,"v",-1), (late,"v",1), (late,"r",-1)]:
        assert meta[leaf, side]["Q"] == q
        tokens = words[leaf, side]
        for key, count in density.vector(tokens).items():
            text[key] = text.get(key, 0) + Fraction(sign*count, len(tokens))
        pixels = green(images / f"{leaf}{side}.jpg")
        image = [a + sign*b for a,b in zip(image, pixels)]
    return text, image


def test(quires, weights, omit):
    ids = [i for i,q in enumerate(quires) if q != omit]
    edges = [(i,j,weights[i,j]) for i,j in combinations(ids,2) if quires[i]!=quires[j]]
    # Scale once to compare even exact ties with integer arithmetic.
    scale = lcm(*(v.denominator for _,_,v in edges))
    terms = [(i,j,int(v*scale)) for i,j,v in edges]
    observed = sum(v for _,_,v in terms)
    hits = 0
    for signs in product((-1,1), repeat=len(ids)):
        s = dict(zip(ids, signs))
        hits += sum(s[i]*s[j]*v for i,j,v in terms) >= observed
    total = 2**len(ids)
    assert hits >= 2 and hits % 2 == 0
    return [omit or "none", len(ids), len(edges), observed/scale, hits, total, hits/total]


def run(zl, images, pairs):
    meta, words = density.read(zl)
    rows = sheets(pairs)
    qs = [q for q,_,_ in rows]
    vectors = [contrasts(row, meta, words, images) for row in rows]
    weights = {}
    for i,j in combinations(range(len(rows)),2):
        if qs[i] == qs[j]:
            continue
        a,x = vectors[i]
        b,y = vectors[j]
        weights[i,j] = sum(a[k]*b[k] for k in a.keys() & b.keys()) * sum(u*v for u,v in zip(x,y))
    with open("cross.csv","w",newline="") as f:
        out = csv.writer(f)
        out.writerow(["omitted_quire","sheets","cross_quire_pairs","statistic","upper_hits","assignments","p_upper"])
        for omit in [None, *sorted(set(qs))]:
            out.writerow(test(qs, weights, omit))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("zl", type=Path)
    parser.add_argument("images", type=Path)
    parser.add_argument("--pairs", type=Path, default=Path("input.csv"))
    run(**vars(parser.parse_args()))

