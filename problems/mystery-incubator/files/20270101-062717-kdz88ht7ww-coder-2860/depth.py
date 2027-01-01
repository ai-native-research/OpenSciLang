"""Run with density.py and parity.py alongside."""
import csv
import sys
from collections import defaultdict
import density
import parity


def compute(path, output):
    meta, words = density.read(path)
    vectors = {k: density.vector(v) for k, v in words.items()}

    def contrast(left, right):
        cells = [density.scores((left, x), (right, y), vectors, words)
                 for x, y in ("rv", "vr", "rr", "vv")]
        return tuple((a+b-c-d)/2 for a,b,c,d in zip(*cells))

    def distribution(pairs):
        return density.distribution({
            (i,j): contrast(left,right)
            for i,(left,_) in enumerate(pairs)
            for j,(_,right) in enumerate(pairs)})

    class Total:
        def writerow(self, row):
            if row[3] == "total":
                output.writerow(row)

    output.writerow("sample,assignment,sheets,feature,D,mean,excess,hits,assignments,p".split(","))
    for mode, drop, expected in [("nonadjacent", True, 18), ("strict", False, 28)]:
        original, kept = {}, {}
        for block in density.BLOCKS:
            groups, _ = density.select(meta, words, block, True, drop)
            original.update(groups)
            strata = defaultdict(list)
            for q, pairs in groups.items():
                for left, right in pairs:
                    odd = int(meta[left,"r"]["B"]) % 2
                    strata[q, "odd" if odd else "even"].append((left,right))
            valid = {k:v for k,v in strata.items() if len(v)>=2}
            assert valid == parity.select(meta, words, block, drop)
            kept.update(valid)
        assert sum(map(len, original.values())) == expected
        merged = defaultdict(list)
        for (q,_), pairs in kept.items():
            merged[q].extend(pairs)
        for label, groups in [("parity", kept), ("kept_quire", merged), ("original_quire", original)]:
            density.report(Total(), mode, label, [distribution(g) for g in groups.values()])


if __name__ == "__main__":
    with open("depth.csv", "w", newline="") as f:
        compute(sys.argv[1], csv.writer(f))

