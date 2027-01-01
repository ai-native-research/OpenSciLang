"""Usage: python face.py ../bundle522/full/scores.csv"""
import csv
import sys
from collections import defaultdict
from statistics import fmean

leaves = [i for i in range(2, 32) if i not in (11, 12, 13)]
modes = {"horizontal": "horizontal", "direct": "identity", "identity": "identity"}


def main(path):
    groups = defaultdict(dict)
    with open(path, newline="", encoding="utf-8-sig") as src:
        for row in csv.DictReader(src):
            if row["mode"] not in modes or row["direction"] != "both":
                continue  # both is the supplied mean of rv and vr
            i, j = int(row["leaf_r"]), int(row["leaf_v"])
            if i in leaves and abs(i - j) <= 1:
                key = row["recto"], row["verso"], row["threshold"], modes[row["mode"]]
                groups[key][i, j] = float(row["score"])

    labels = ["recto", "verso", "threshold", "mode"]
    wins = ["same_beats_both", "facing_beats_opposite"]
    with open("per_leaf.csv", "w", newline="") as detail, open("summary.csv", "w", newline="") as out:
        leaf, summary = csv.writer(detail), csv.writer(out)
        leaf.writerow(labels + ["leaf_r", "same", "facing", "opposite"] + wins)
        summary.writerow(labels + ["n", "mean_same", "mean_facing", "mean_opposite"] + wins)
        for key, scores in sorted(groups.items()):
            rows = []
            for i in leaves:
                s, f, o = (scores[i, j] for j in (i, i - 1, i + 1))
                rows.append((s, f, o, int(s > max(f, o)), int(f > o)))
                leaf.writerow((*key, i, *rows[-1]))
            s, f, o, a, b = zip(*rows)
            summary.writerow((*key, len(rows), fmean(s), fmean(f), fmean(o), sum(a), sum(b)))


if __name__ == "__main__":
    main(sys.argv[1])
