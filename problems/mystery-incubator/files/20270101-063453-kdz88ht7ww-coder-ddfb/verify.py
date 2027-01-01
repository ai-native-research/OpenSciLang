"""Enumerate intact later-leaf assignments in the five HA1 quires."""
import argparse
from collections import Counter
from itertools import permutations, product
from pathlib import Path
import re

import numpy as np
from PIL import Image

SHEETS = dict(A=[(2,7),(3,6)], B=[(9,16),(10,15),(11,14)],
              C=[(17,24),(18,23),(19,22)], D=[(25,32),(27,30)],
              G=[(49,56),(51,54)])
PAGES = {f"{n}{side}": q for q, pairs in SHEETS.items()
         for pair in pairs for n in pair for side in "rv"}


def text_vectors(path):
    counts = {p: Counter() for p in PAGES}
    sizes = Counter()
    checked = set()
    for line in path.read_text(encoding="latin1").splitlines():
        header = re.match(r"<f(\d+[rv])>", line)
        if header and header[1] in PAGES:
            page = header[1]
            tags = dict(re.findall(r"\$(\w)=(\w+)", line))
            assert [tags[k] for k in "QILH"] == [PAGES[page], "H", "A", "1"]
            checked.add(page)
        locus = re.match(r"<f(\d+[rv])\.\d+,.P[^>]*>(.*)", line)
        if not locus or locus[1] not in PAGES:
            continue
        page = locus[1]
        reading = re.sub(r"\[([^:\]]*):[^\]]*\]", r"\1", locus[2])
        for raw in re.split(r"<[^>]*>|[.,\s]+", reading):
            word = re.sub("[^a-z]", "", raw)
            if word:
                counts[page].update(zip("^"+word, word+"$"))
                sizes[page] += 1
    assert checked == set(PAGES) == set(sizes) and min(sizes.values()) >= 20
    print("pages", len(sizes), "tokens", sum(sizes.values()), "minimum", min(sizes.values()))
    keys = sorted(set().union(*counts.values()))
    return {p: np.array([c[k] for k in keys]) / sizes[p] for p,c in counts.items()}


def green(path):
    with Image.open(path) as im:
        w,h = im.size
        x,y = w//10,h//10
        rgb = np.asarray(im.convert("RGB").crop((x,y,w-x,h-y)), dtype=np.int16)
    r,g,b = rgb.transpose(2,0,1)
    mask = (g > r) & (g > b+10)
    return np.array([tile.mean() for row in np.array_split(mask,4,axis=0)
                     for tile in np.array_split(row,4,axis=1)])


def contrasts(pairs, vectors, similarity):
    def d(i,j):
        def s(a,b):
            return similarity(vectors[f"{i}{a}"], vectors[f"{j}{b}"])
        return (s("r","v")+s("v","r")-s("r","r")-s("v","v"))/2
    return np.array([[d(i,j) for _,j in pairs] for i,_ in pairs])


def center(m):
    return m - m.mean(0) - m.mean(1,keepdims=True) + m.mean()


def report(label, blocks):
    choices = []
    for m in blocks:
        rows = np.arange(len(m))
        choices.append([m[rows,cols].sum() for cols in permutations(rows)])
    scores = np.array([sum(a)/12 for a in product(*choices)])
    assert len(scores) == 288
    # First permutation in each block is identity. Include numerical ties.
    tied = np.isclose(scores, scores[0], rtol=1e-12, atol=1e-18)
    upper = np.count_nonzero((scores > scores[0]) | tied)
    print(label, "observed %.15g mean %.15g upper %d/288 ties %d" %
          (scores[0], scores.mean(), upper, tied.sum()))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("transcription", type=Path)
    parser.add_argument("images", type=Path)
    args = parser.parse_args()
    words = text_vectors(args.transcription)
    t = [contrasts(pairs,words,np.dot) for pairs in SHEETS.values()]
    report("text", t)
    files = {p: args.images / (p+".jpg") for p in PAGES}
    missing = sorted(p for p,f in files.items() if not f.is_file())
    if missing:
        raise SystemExit("Missing images: "+", ".join(missing))
    tiles = {p: green(f) for p,f in files.items()}
    v = [contrasts(pairs,tiles,lambda a,b: -np.mean((a-b)**2))
         for pairs in SHEETS.values()]
    report("visual", v)
    report("association", [center(a)*center(b) for a,b in zip(t,v)])


if __name__ == "__main__":
    main()
