"""Hydrogen-bond classes and ice core of the MB-pol structures, with the definitions of water.py."""
import sys
from collections import Counter
from pathlib import Path
sys.path.insert(0, str(Path(sys.argv[1]).resolve().parent))
import water

for f in sys.argv[2:]:
    _, mols = next(water.read(f))
    b = water.bonds(mols)
    don, acc = Counter(i for i, _ in b), Counter(j for _, j in b)
    cls = Counter(f"{'D' * don[i]}{'A' * acc[i]}" for i in range(len(mols)))
    kind, core = water.ice(mols)
    print(Path(f).name, "n", len(mols), "bonds", len(b), "DDAA", cls["DDAA"], "core", len(core),
          "classes", dict(sorted(cls.items())))
