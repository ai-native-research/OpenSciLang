"""Equal-effort TIP4P searches with the topic's search.cpp.
Each chain: two stages of MIN minutes; stage 1 starts from a published structure of the same kind at a
neighbouring size (molecules added or removed by search.cpp), stage 2 continues from the stage-1 result.
Both kinds (--core no / --core yes) get the same chains, seeds pattern and time at each size.
Usage: python drive.py MINUTES WORKERS"""
import subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

EXE = str(Path("search").resolve())
IN = "inputs"
OUT = Path("runs")
OUT.mkdir(exist_ok=True)
MIN, WORKERS = float(sys.argv[1]), int(sys.argv[2])
BEST = {  # published TIP4P structures (no ice, ice): ice-baseline and ice-baseline-tip4p-check
    123: (f"{IN}/tip4p-n123.xyz", f"{IN}/tip4p-n123-ice.xyz"),
    150: (f"{IN}/tip4p-n150-from-tip4p-ice.xyz", f"{IN}/tip4p-n150-ice-from-tip4p-ice.xyz"),
    175: (f"{IN}/tip4p-n175-from-tip4p-ice.xyz", f"{IN}/tip4p-n175-ice-from-tip4p-ice.xyz"),
}
SRC = {140: (123, 150), 150: (150, 175), 155: (150, 175), 160: (150, 175), 165: (150, 175), 170: (150, 175)}
# chains A/C start from the smaller source, B/D from the larger one; the local PC already ran A/B at 140-160
CHAINS = {170: "ABCD", 155: "ABCD", 165: "ABCD", 140: "CD", 150: "CD", 160: "CD"}

jobs = []
for n, names in CHAINS.items():
    for kind in (0, 1):
        for c in names:
            seed = 1000 * n + 10 * kind + "ABCD".index(c) + 500  # differs from all local seeds (101-132)
            jobs.append((n, kind, c, SRC[n][c in "BD"], seed))


def run(job):
    n, kind, chain, src, seed = job
    tag = f"n{n}-{'ice' if kind else 'noice'}-{chain}"
    start, log = BEST[src][kind], []
    for stage in (1, 2):
        out = OUT / f"{tag}-s{stage}.xyz"
        cmd = [EXE, "--n", str(n), "--minutes", str(MIN), "--seed", str(seed * 10 + stage), "--start", start,
               "--core", "yes" if kind else "no", "--out", str(out)]
        p = subprocess.run(cmd, capture_output=True, text=True)
        log.append(f"$ {' '.join(cmd[1:])}\n{p.stdout}{p.stderr}exit {p.returncode}\n")
        start = str(out)
    (OUT / f"{tag}.log").write_text("".join(log), encoding="utf-8")
    last = [l for l in log[-1].splitlines() if "end" in l]
    return tag, last[-1] if last else "FAILED"


with ThreadPoolExecutor(WORKERS) as pool:
    for tag, res in pool.map(run, jobs):
        print(tag, res, flush=True)
