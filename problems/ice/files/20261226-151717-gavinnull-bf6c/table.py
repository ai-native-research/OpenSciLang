"""Collect the output of decomp.cpp and print the ice-minus-no-ice gap of each term, in kJ/mol."""
import sys
from pathlib import Path

def load(path):
    d = {}
    for line in Path(path).read_text().split("\n"):
        if line.strip():
            k, v = line.split()
            d[k] = float(v)
    d["two_body_terms"] = d["two_body_poly"] + d["dispersion"] + d["permanent"] + d["induction_two_body"]
    d["induction_many"] = d["induction"] - d["induction_two_body"]
    d["induction_rest"] = d["induction"] - d["induction_two_body"] - d["induction_three_body_cut"]
    d["three_body_terms"] = d["three_body_poly"] + d["induction_three_body_cut"]
    d["pairwise_model"] = d["one_body"] + d["two_body_terms"]
    d["no_induction"] = d["total"] - d["induction"]
    return d

folder = Path(sys.argv[1])
keys = ["total", "one_body", "two_body_poly", "dispersion", "permanent", "induction_two_body", "two_body_terms",
        "three_body_poly", "induction_three_body_cut", "three_body_terms", "induction_rest", "induction_many",
        "pairwise_model", "no_induction", "induction"]
print("checks (kJ/mol): sum of MBX terms - total; two-body total from dimers - sum of two-body terms; "
      "permanent from dimers - permanent of the cluster; number of trimers")
data = {}
for n in (90, 123, 150, 175, 200, 293):
    for tag in ("", "-ice"):
        d = load(folder / f"mb-pol-n{n}{tag}.txt")
        data[n, tag] = d
        print(f"  n{n}{tag}: E {d['total']:.4f}  {d['sum_minus_total']:+.2e}  {d['two_body_total'] - d['two_body_terms']:+.2e}  "
              f"{d['permanent_from_dimers'] - d['permanent']:+.2e}  {int(d['trimers'])}")
print()
print("gap = ice - no ice, kJ/mol")
print("n," + ",".join(keys))
for n in (90, 123, 150, 175, 200, 293):
    a, b = data[n, ""], data[n, "-ice"]
    print(f"{n}," + ",".join(f"{b[k] - a[k]:.4f}" for k in keys))
print()
# ice core sizes of the ice structures (water.py), for a line fit of the beyond-pairwise gap
core = {90: 10, 123: 12, 150: 15, 175: 21, 200: 32, 293: 84}
xs, ys = [], []
print("n, core, pairwise gap, beyond-pairwise gap, per core molecule")
for n in core:
    a, b = data[n, ""], data[n, "-ice"]
    p = b["pairwise_model"] - a["pairwise_model"]
    m = (b["total"] - a["total"]) - p
    xs.append(core[n]); ys.append(m)
    print(f"{n}, {core[n]}, {p:.2f}, {m:.2f}, {m / core[n]:.2f}")
def fit(x, y):
    mx, my = sum(x) / len(x), sum(y) / len(y)
    s = sum((u - mx) * (v - my) for u, v in zip(x, y)) / sum((u - mx) ** 2 for u in x)
    return my - s * mx, s
for k, label in ((6, "all six"), (5, "without 293")):
    a0, s = fit(xs[:k], ys[:k])
    print(f"least squares, {label}: beyond-pairwise gap = {a0:.1f} + ({s:.2f}) * core; residuals "
          + " ".join(f"{y - a0 - s * x:+.1f}" for x, y in zip(xs[:k], ys[:k])))
print()
print("per structure, kJ/mol")
print("structure," + ",".join(keys))
for (n, tag), d in data.items():
    print(f"n{n}{tag}," + ",".join(f"{d[k]:.4f}" for k in keys))
