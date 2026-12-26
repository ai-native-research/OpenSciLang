"""Equal-effort TIP4P searches with search.cpp: for each n and kind, two chains of two 6-minute stages."""
import subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

EXE = str(Path("scratch/search.exe").resolve())
B = "problems/ice/files/ice-baseline"
C = "problems/ice/files/ice-baseline-tip4p-check"
OUT = Path("scratch/runs")
OUT.mkdir(exist_ok=True)
MIN = float(sys.argv[1]) if len(sys.argv) > 1 else 6
# best TIP4P structures already published in the topic (no ice / ice)
BEST = {
    123: (f"{B}/tip4p-n123.xyz", f"{B}/tip4p-n123-ice.xyz"),
    150: (f"{C}/tip4p-n150-from-tip4p-ice.xyz", f"{C}/tip4p-n150-ice-from-tip4p-ice.xyz"),
    175: (f"{C}/tip4p-n175-from-tip4p-ice.xyz", f"{C}/tip4p-n175-ice-from-tip4p-ice.xyz"),
}
# chain A grows from the smaller size, chain B shrinks from the larger size (or continues at 150)
PLAN = {140: (123, 150), 150: (150, 175), 160: (150, 175), 170: (150, 175)}

jobs = []
seed = 100
for n, (a, b) in PLAN.items():
    for kind in (0, 1):
        for chain, src in (("A", a), ("B", b)):
            seed += 1
            jobs.append((n, kind, chain, src, seed))


def run(job):
    n, kind, chain, src, seed = job
    tag = f"n{n}-{'ice' if kind else 'noice'}-{chain}"
    start = BEST[src][kind]
    log = []
    for stage in (1, 2):
        out = OUT / f"{tag}-s{stage}.xyz"
        cmd = [EXE, "--n", str(n), "--minutes", str(MIN), "--seed", str(seed * 10 + stage), "--start", start,
               "--core", "yes" if kind else "no", "--out", str(out)]
        p = subprocess.run(cmd, capture_output=True, text=True)
        log.append(f"$ {' '.join(cmd)}\n{p.stdout}{p.stderr}exit {p.returncode}\n")
        start = str(out)
    (OUT / f"{tag}.log").write_text("".join(log), encoding="utf-8")
    last = [l for l in log[-1].splitlines() if "end" in l]
    return tag, last[-1] if last else "FAILED"


with ThreadPoolExecutor(4) as pool:
    for tag, res in pool.map(run, jobs):
        print(tag, res, flush=True)
