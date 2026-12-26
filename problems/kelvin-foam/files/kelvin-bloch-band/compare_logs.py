"""Read-only arithmetic on the published data, no imports from their code.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. Sources: GavinNull
(kelvin-double-bloch, kelvin-bloch-k) and Ephemeral6
(20261226-151308-ephemeral6-c142). See README for attribution and units.
"""

import json
import re
import sys
from collections import defaultdict
from decimal import Decimal as D
from decimal import localcontext
from itertools import combinations_with_replacement
from pathlib import Path


def rows(path):
    for i, line in enumerate(path.read_text().splitlines(), 1):
        if line.strip():
            yield i, json.loads(line, parse_float=D)


def complex_scan(folder):
    for m in (8, 12, 16, 24):
        groups = defaultdict(list)
        for line, row in rows(folder / f"scan_m{m}.jsonl"):
            if "k" not in row:
                continue
            t = tuple(row["k"])
            assert row["rankJ"] == 7 + int(any(t)) and row["below"] == 0
            groups[t].append((line, row["lam"]))
        n = 8 if m <= 12 else 4
        grid = [D(j) / n for j in range(n + 1)]
        assert all(t[::-1] in groups for t in combinations_with_replacement(grid, 3))
        count = sum(len(r) for r in groups.values())
        dup = [[i for i, _ in r] for r in groups.values() if len(r) > 1]
        assert (count, len(groups)) == ((219, 216) if n == 8 else (75, 75))
        print("mesh, rows, distinct, duplicate lines", m, count, len(groups), dup)
    # Mesh 24. The subtracted translation value is a discrete pseudozero.
    (mass,) = [
        sum(r["m_eff_xyz"]) / 3
        for _, r in rows(folder / "meff_out.txt")
        if r["m"] == 24
    ]
    pi = D("3.1415926535897932384626433832795028841971693993751")
    k = D(1) / 16
    u = round(k / D(2).sqrt(), 12)
    ((i0, zero),) = groups[0, 0, 0]
    print("mesh 24, mean mass, Gamma line", mass, i0)
    for t, j, goal in [((k, 0, 0), 0, ".42686031"), ((u, u, 0), 1, ".44507198")]:
        ((i, lam),) = groups[t]
        c = (lam[j] - zero[0]) * mass / (2 * (pi * k) ** 2)
        assert round(c, 8) == D(goal)
        print("line, branch, C, 8C/7.05112", i, j + 1, c, 8 * c / D("7.05112"))


def signs(path):
    tail = path.read_text().split("m=36 chain=")[1]
    values = re.findall(
        r"sector \(1, (\d), (\d)\): lowest \[([\d.]+).*?ARPACK cluster size (\d+)", tail
    )
    assert values == [
        ("0", "0", "1.0356931", "2"),
        ("1", "0", "1.9942356", "1"),
        ("1", "1", "2.9951205", "6"),
    ]
    print("mesh 36: X, M, R (observed)", [(x, n) for _, _, x, n in values])


def explicit(path):
    text = path.read_text()
    values = re.findall(
        r"m=(\d+) rep=\([^\n]*?\) cells=(\d+) .*?rank J=(\d+) [^\n]*?"
        r"#neg eig of Z\^T H Z \(mass-free\)=(\d+)",
        text,
        flags=re.DOTALL,
    )
    got = sorted(tuple(map(int, v)) for v in values)
    assert got == sorted(
        (m, n, n - 1, 0) for n, end in [(16, 4), (64, 2)] for m in range(1, end + 1)
    )
    print("explicit runs: mesh, cells, rank, negatives", got)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit("run without -O: compare_logs.py [KELVIN_FOAM_FILES]")
    base = (
        Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).resolve().parents[1]
    )
    with localcontext() as ctx:
        ctx.prec = 42
        signs(base / "kelvin-double-bloch" / "run_tight.log")
        complex_scan(base / "kelvin-bloch-k")
        explicit(base / "20261226-151308-ephemeral6-c142" / "mycheck.log")
    print("PASS: log comparison only")
