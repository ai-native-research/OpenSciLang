"""Run python -B layout.py ../starter_data/ZL3b-n.txt with density.py on the import path."""
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path
import density


def extract(path):
    lines = defaultdict(list)
    for row in Path(path).read_text(encoding="utf-8").splitlines():
        match = re.match(r"<f(\d+)([rv])\.\d+,.P[^>]*>\s+(.*)", row)
        if match:
            raw = re.sub(r"<![^>]*>", "", match[3])
            raw = re.sub(r"\[([^\]]*)\]", lambda m: m[1].split(":")[0], raw)
            fields = re.split(r"<[^>]+>|[., ]+", raw)
            tokens = [re.sub("[^a-z]", "", f) for f in fields]
            lines[int(match[1]), match[2]].append(list(filter(bool, tokens)))
    return lines


def run(path):
    meta, words = density.read(path)
    lines = extract(path)
    flat = {p: [w for row in rows for w in row] for p, rows in lines.items()}
    assert {p: v for p, v in flat.items() if v} == dict(words)
    groups = {}
    for block in density.BLOCKS:
        selected, _ = density.select(meta, words, block, True, True)
        assert groups.keys().isdisjoint(selected)
        groups.update(selected)
    pages = {(leaf, side) for pairs in groups.values() for pair in pairs
             for leaf in pair for side in "rv"}
    assert len(pages) == 72 and sum(map(len, groups.values())) == 18
    inside, edge = {}, {}
    for p in pages:
        inside[p] = [w for row in lines[p] for w in row[1:-1]]
        edge[p] = [w for row in lines[p] for i, w in enumerate(row)
                   if i == 0 or i == len(row)-1]
        assert inside[p]
    rows = [row for p in pages for row in lines[p]]
    print("pages, loci, short loci, original tokens, retained tokens, minimum retained",
          len(pages), len(rows), sum(len(r) <= 2 for r in rows),
          sum(len(words[p]) for p in pages), sum(map(len, inside.values())),
          min(map(len, inside.values())))
    full, e, t = [{p: density.vector(source[p]) for p in pages}
                  for source in (words, edge, inside)]
    assert all(full[p] == e[p] + t[p] for p in pages)

    def cell(a, b):
        def dot(left, right, denom=words):
            return density.scores(a, b, {a: left[a], b: right[b]}, denom)
        values = dict(original=dot(full, full), EE=dot(e, e), EI=dot(e, t),
                      IE=dot(t, e), II=dot(t, t), trimmed=dot(t, t, inside))
        values["cross"] = tuple(x+y for x, y in zip(values["EI"], values["IE"]))
        for orig, ee, cross, ii in zip(*(values[k] for k in ("original","EE","cross","II"))):
            assert orig == ee + cross + ii
        return values

    pool = defaultdict(list)
    for pairs in groups.values():
        matrices = defaultdict(dict)
        for i, (early, _) in enumerate(pairs):
            for j, (_, late) in enumerate(pairs):
                cells = [cell((early, x), (late, y)) for x, y in ("rv","vr","rr","vv")]
                for name in cells[0]:
                    matrices[name][i,j] = tuple((rv+vr-rr-vv)/2 for rv,vr,rr,vv
                                                in zip(*(c[name] for c in cells)))
        for name, matrix in matrices.items():
            pool[name].append(density.distribution(matrix))
    with open("layout.csv", "w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow("component group sheets feature D mean excess hits assignments p".split())
        for name, data in pool.items():
            density.report(writer, name, "pooled", data)


if __name__ == "__main__":
    run(sys.argv[1])
