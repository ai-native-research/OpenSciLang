"""Compare printed 4x4 energies with exact outward intervals.

Only the two CSVs are read. No calculations from the older study are imported.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import csv
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f)


def check():
    grid = {Q(t["g"]): t for t in rows(HERE / "grid.csv")}
    total = by_context = 0
    exceptions = []
    for t in rows(HERE.parent / "qsl-torus-sources" / "energies.csv"):
        if t["L"] != "4":
            continue
        control = t["source"] == "VB" and t["method"] == "DMRG" and Q(t["g"]) == Q(1, 2)
        if t["kind"] != "ED" and not control:
            continue
        g, source, raw = t["g"], t["source"], t["raw"]
        record = grid[Q(g)]
        # Compare in original units. Pauli means the total energy for sigma_i.sigma_j.
        factor = {"e": 1, "E": 16, "Pauli": 64}[t["unit"]]
        low, high = (factor * Q(record[f"per_site_{x}"]) for x in ("lo", "hi"))
        places = len(raw.split(".")[1])
        step = Q(1, 10**places)
        a, b = (Q(raw) - high) / step, (Q(raw) - low) / step
        if not a < b or round(low / step) != round(high / step):
            raise ArithmeticError(f"need a sharper interval: {source} {g}")
        nearest = round(low / step)
        # All observations are separated from half-integer boundaries.
        if not nearest - Q(1, 2) < low / step < high / step < nearest + Q(1, 2):
            raise ArithmeticError("possible tie")
        digits = str(abs(nearest)).zfill(places + 1)
        target = ("-" if nearest < 0 else "") + digits[:-places] + "." + digits[-places:]
        if not control:
            total += 1
            by_context += t["bc"] == "context"
        if control or Q(raw) != Q(target):
            # Outward bounds in units of the last printed decimal.
            lo, hi = a * 10**6 // 1, -((-b * 10**6) // 1)
            print(source, t["method"], g, raw, target, lo, hi)
            exceptions.append((source, t["method"], g, target, lo, hi))
    print("ED:", total, "including indirect boundaries:", by_context)
    return exceptions, total, by_context


if __name__ == "__main__":
    check()
