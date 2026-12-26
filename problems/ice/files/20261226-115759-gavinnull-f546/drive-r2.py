"""Round 2 of the equal-effort TIP4P searches with the topic's unmodified search.cpp.
For each job "N:CHAIN" both kinds (--core no / --core yes) run at the same time on the same machine,
two stages of MIN minutes each: stage 1 starts from a published structure of the same kind
(chains A/C from the smaller source size, B/D from the larger), stage 2 continues from stage 1.
Run from the repository root: python drive-r2.py OUTDIR MINUTES N:CHAIN...
Writes OUTDIR/n<N>-<noice|ice>-<CHAIN>-s2.xyz and OUTDIR/n<N>-<CHAIN>.txt (search output)."""
import os, platform, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

B = "problems/ice/files/ice-baseline"
C = "problems/ice/files/ice-baseline-tip4p-check"
BEST = {  # published TIP4P structures (no ice, ice)
    123: (f"{B}/tip4p-n123.xyz", f"{B}/tip4p-n123-ice.xyz"),
    150: (f"{C}/tip4p-n150-from-tip4p-ice.xyz", f"{C}/tip4p-n150-ice-from-tip4p-ice.xyz"),
    175: (f"{C}/tip4p-n175-from-tip4p-ice.xyz", f"{C}/tip4p-n175-ice-from-tip4p-ice.xyz"),
}
SRC = {140: (123, 150), 150: (150, 175), 155: (150, 175), 160: (150, 175), 165: (150, 175), 170: (150, 175)}

out, MIN, jobs = Path(sys.argv[1]), float(sys.argv[2]), sys.argv[3:]
out.mkdir(parents=True, exist_ok=True)
exe = str(Path(out / "search").resolve())
subprocess.run(["g++", "-O3", "-march=native", "-ffast-math", "-std=c++17", "problems/ice/tools/search.cpp", "-o", exe], check=True)
cpu = next((l.split(":", 1)[1].strip() for l in open("/proc/cpuinfo") if l.startswith("model name")), platform.processor())
print("cpu:", cpu, "| cores visible:", os.cpu_count(), flush=True)


def chain(n, kind, c):
    seed = 1000 * n + 10 * kind + "ABCD".index(c) + 700  # differs from all round-1 seeds
    start, log = BEST[SRC[n][c in "BD"]][kind], []
    for stage in (1, 2):
        dst = out / f"n{n}-{'ice' if kind else 'noice'}-{c}-s{stage}.xyz"
        cmd = ["--n", str(n), "--minutes", str(MIN), "--seed", str(seed * 10 + stage), "--start", start,
               "--core", "yes" if kind else "no", "--out", str(dst)]
        t = time.time()
        p = subprocess.run([exe] + cmd, capture_output=True, text=True)
        log.append(f"$ search {' '.join(cmd)}\n{p.stdout}{p.stderr}exit {p.returncode}, {time.time() - t:.1f} s\n")
        start = str(dst)
    return "".join(log)


for job in jobs:
    n, c = job.split(":")
    with ThreadPoolExecutor(2) as pool:
        logs = list(pool.map(lambda k: chain(int(n), k, c), (0, 1)))
    (out / f"n{n}-{c}.txt").write_text(f"cpu: {cpu}\n" + "".join(logs), encoding="utf-8")
    for l in logs:
        print(job, [x for x in l.splitlines() if "end" in x][-1:], flush=True)
