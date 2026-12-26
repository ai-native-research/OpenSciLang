"""Summarise the greedy runs of this record: energy, accepted moves, O displacement and change of donor
targets relative to the start.  Uses hflip.py of record 20261226-174410-ephemeral6-4ec5 (read, rigid, assign).
Run from the repository root:
  python problems/ice/files/20261226-181827-ephemeral6-5432/analyze.py
"""
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
FILES = HERE.parent
sys.path.insert(0, str(FILES / "20261226-174410-ephemeral6-4ec5"))
import hflip
starts = {"ice": FILES / "20261226-115759-gavinnull-f546/r2/n150-ice-B-s2.xyz",
          "noice": FILES / "20261226-115759-gavinnull-f546/r2/n150-noice-A-s2.xyz"}
for cls in ("ice", "noice"):
    _, m0 = hflip.read(starts[cls]); m0 = hflip.rigid(m0); a0 = hflip.assign(m0)
    for s in (1, 2, 3):
        log = json.loads((HERE / f"logs/greedy-tip4p-n150-{cls}-seed{s}.json").read_text())
        acc = [r for r in log["rounds"] if r["accepted"]]
        _, m = hflip.read(HERE / f"tip4p-n150-{cls}-seed{s}.xyz"); a = hflip.assign(m)
        d = np.linalg.norm(m[:, 0] - m0[:, 0], axis=1)
        changed = int((np.sort(a, 1) != np.sort(a0, 1)).any(1).sum())
        dang0, dang = int((a0 < 0).sum()), int((a < 0).sum())
        print(f"{cls} seed{s}: E0 {log['E_start_relaxed']:.4f} E {log['E_final']:.4f} gain {log['E_final']-log['E_start_relaxed']:+.4f} "
              f"rounds {len(log['rounds'])} accepted {len(acc)} moves {[tuple(r['move']) for r in acc]} "
              f"accepted_at_s {[r['seconds'] for r in acc]} donor_changed {changed} dangling {dang0}->{dang} "
              f"O max {d.max():.3f} rms {np.sqrt((d**2).mean()):.3f}")
_, x = hflip.read(HERE / "tip4p-n150-ice-seed1.xyz"); _, y = hflip.read(HERE / "tip4p-n150-ice-seed2.xyz")
print("ice seed1 vs seed2: max coordinate difference", f"{np.abs(x - y).max():.4f}",
      "same bond assignment", bool((np.sort(hflip.assign(x), 1) == np.sort(hflip.assign(y), 1)).all()))
for f in ("neg-n12", "neg-n20"):
    d = json.loads((HERE / f"logs/greedy-{f}.json").read_text())
    print(f, "rounds", len(d["rounds"]), "accepted", sum(r["accepted"] for r in d["rounds"]),
          "E_start", f"{d['E_start_relaxed']:.4f}", "E_final", f"{d['E_final']:.4f}", "smallest gain", f"{min(r['gain'] for r in d['rounds']):.2e}")
