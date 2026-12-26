"""Induced molecular dipoles by kind of molecule: ice core (CHILL+ cluster of >= 10), DDAA, all others.
Usage: dipstats.py WATER_PY XYZ_DIR DIP_DIR. Dipoles from dipoles.cpp, in e*angstrom, printed in debye.
'all DDAA' includes every molecule with exactly two donated and two accepted bonds (core or not, and
isolated ice-like molecules of the ice-free clusters); 'core DDAA' restricts the core to such molecules."""
import sys
from collections import Counter
from pathlib import Path
sys.path.insert(0, str(Path(sys.argv[1]).resolve().parent))
import water

DEBYE = 4.80321
xyz, dip = Path(sys.argv[2]), Path(sys.argv[3])
print("structure | mean induced dipole (D): all, all DDAA, core, core DDAA, core min, non-core DDAA, rest | "
      "counts core (non-DDAA core classes) / all DDAA / rest")
for n in (90, 123, 150, 175, 200, 293):
    for tag in ("", "-ice"):
        name = f"mb-pol-n{n}{tag}"
        _, mols = next(water.read(xyz / f"{name}.xyz"))
        rows = [list(map(float, l.split()[1:])) for l in (dip / f"{name}.txt").read_text().splitlines()[1:]]
        b = water.bonds(mols)
        don, acc = Counter(i for i, _ in b), Counter(j for _, j in b)
        cls = lambda i: "D" * don[i] + "A" * acc[i]
        kind, cl = water.ice(mols)
        core = set(cl) if len(cl) >= 10 else set()
        ddaa = {i for i in range(len(mols)) if cls(i) == "DDAA"}
        groups = [range(len(mols)), ddaa, core, core & ddaa, ddaa - core, set(range(len(mols))) - ddaa - core]
        mean = lambda g: f"{sum(rows[i][1] for i in g) / len(g) * DEBYE:.4f}" if g else "nan"
        cmin = f"{min(rows[i][1] for i in core) * DEBYE:.4f}" if core else "nan"
        odd = {i: cls(i) for i in sorted(core - ddaa)}
        print(f"{name} | " + " ".join(mean(g) for g in groups[:4]) + f" {cmin} " + " ".join(mean(g) for g in groups[4:]) +
              f" | {len(core)} {odd} / {len(ddaa)} / {len(groups[5])}")
