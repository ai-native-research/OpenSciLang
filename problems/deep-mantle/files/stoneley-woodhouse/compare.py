"""Post-seal comparison only. The blind experiment never imports this module.

By default read published numbers only. Passing --rerun-depth also executes
the pinned, reviewed stoneley-depth/modes.py for its unprinted 200 km weight.
CC BY 4.0, dainuofei.
"""

import argparse
import csv
import hashlib
import importlib.util
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
from experiment import CENTRES, DEPTHS, write
from waves import earthscope

KW = "deep-mantle-stoneley-kernel-weights"
SD = "stoneley-depth"
GV = "20261226-134121-gavinnull-0687"
EP = "20261226-151900-ephemeral6-cb6f"
HASHES = {
    f"{SD}/modes.py": "5811641f09f247f92cc2efa41e7a82ed5864107f2338260e1fca4bc1591083f2",
    f"{KW}/stoneley_kernels.py": "9ad7948f3beec79a27233b68a269d9a7556fc15c8a74b1ddfc6903d53703c71a",
    f"{KW}/kernels_summary.json": "a18b5cb0709773cec9d42fe00adf387122cef19a41706727c859e03be631584d",
    f"{GV}/modes.json": "2465714dad20ef2bbae1f84e26f7c4a9103f876c24eca5154d0e3bb10f515ea6",
    f"{EP}/cowling_10km.txt": "99d9ec65ce545c17e1bca85c61ce2beb1b6dda63d67e722ec3d9673b4c1b0e4e",
}


def pinned(problem, name):
    path = problem / "files" / name
    if hashlib.sha256(path.read_bytes()).hexdigest() != HASHES[name]:
        raise ValueError(f"Reference changed, stop and review {name}.")
    return path


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def weights(problem):
    doc = json.loads(pinned(problem, f"{KW}/kernels_summary.json").read_text("utf8"))
    return {r["mode"]: r for r in doc["modes"]}


def printed_depth(problem):
    # Public table gives 100, 191, 391 (not 200) in microHz per 0.01.
    lines = (problem / "entries" / f"{SD}.md").read_text("utf8").splitlines()
    out = {}
    for line in lines:
        cols = [c.strip() for c in line.strip("|").split("|")]
        if len(cols) == 7 and cols[0] in CENTRES:
            out[cols[0]] = (float(cols[2]), float(cols[4]) * 100, float(cols[6]) * 100)
    assert set(out) == set(CENTRES)
    return out


def depth_rerun(problem, data):
    """Optional post-seal comparator. Read the pinned module before opting in."""
    earthscope(data / "PREM_1s.csv")  # check the input hash
    spec = importlib.util.spec_from_file_location("old_depth", pinned(problem, f"{SD}/modes.py"))
    sd = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sd)
    m = sd.mesh(data, width=60)  # no lateral mask, hence no extra mask knots
    h = m.r * sd.R - sd.CMB
    out = {}
    for name in CENTRES:
        o = sd.solve(m, name)
        density = sd.kernels(o, 2)[0][2] * m.w * sd.R
        out[name] = (o.f, *(np.sum(density[(h > 0) & (h < d)]) for d in DEPTHS))
    return out


def cowling(problem):
    text = pinned(problem, f"{EP}/cowling_10km.txt").read_text("utf8")
    out = {}
    for line in text.splitlines():
        if not line.split() or line.split()[0] not in CENTRES:
            continue
        item = {k: float(v) for k, v in re.findall(r"'(\w+)': np\.float64\(([^)]+)\)", line)}
        small = item["h0_100"]
        out[line.split()[0]] = (item["f"], small, small + item["h100_391"])
    return out


def pct(x, ref):
    return 100 * (x / ref - 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--problem", type=Path, required=True)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--data", type=Path)
    parser.add_argument("--rerun-depth", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    a = parser.parse_args()
    if a.out.exists() or (a.rerun_depth and not a.data):
        parser.error("Need fresh --out and, for --rerun-depth, --data.")
    kw = weights(a.problem)
    gv = json.loads(pinned(a.problem, f"{GV}/modes.json").read_text("utf8"))
    sd = printed_depth(a.problem)
    ep = cowling(a.problem)
    redo = depth_rerun(a.problem, a.data) if a.rerun_depth else {}
    tables = defaultdict(list)
    k0 = {
        (r["mode"], r["source"]): float(r["A48"])
        for r in rows(a.raw / "integrals.csv")
        if r["s"] == "0"
    }
    for r in rows(a.raw / "summary.csv"):
        name = r["mode"]
        nu = float(r["nu"])
        v = [float(r[f"B{d}"]) for d in DEPTHS]
        w, u = v[0] / v[2], v[1] / v[2]
        f, p, q = sd[name]
        refs = {"SD_print": (f, p, None, q)}
        if name in redo:
            f0, a0, _, c0 = redo[name]
            assert abs(f - f0) < 0.00051 and max(abs(a0 - p), abs(c0 - q)) < 0.051
            refs["SD_60"] = redo[name]
        if name in kw:
            shell = kw[name]["shell_integrals_uHz_per_unit_dlnm"]["K2"]["rho_gen_mean"]
            refs["KW_mean"] = (kw[name]["f_this_uHz"], *(shell[f"h0_{d}"] for d in DEPTHS))
        gvparts = gv[name]["B2_mine"]
        refs["GV"] = (gv[name]["f"], *(100 * sum(gvparts[:i]) for i in (1, 3, 4)))
        for tag, (fr, b100, b200, b391) in refs.items():
            wref = b100 / b391
            uref = b200 / b391 if b200 is not None else ""
            err = pct(w, wref)
            tables["degree2"].append(
                {
                    "mode": name,
                    "source": tag,
                    "nu_ref": fr,
                    "dnu": nu - fr,
                    "B100_ref": b100,
                    "B200_ref": b200,
                    "B391_ref": b391,
                    "w100_ref": wref,
                    "w200_ref": uref,
                    "w100_pct": err,
                    "w200_pct": pct(u, uref) if uref else "",
                    "B100_pct": pct(v[0], b100),
                    "B200_pct": pct(v[1], b200) if b200 is not None else "",
                    "B391_pct": pct(v[2], b391),
                    "within10": abs(err) <= 10,
                }
            )
        # Bounds assuming independent half-unit rounding of the published SD numbers.
        lo, hi = (p - 0.05) / (q + 0.05), (p + 0.05) / (q - 0.05)
        tables["rounding"].append(
            {
                "mode": name,
                "w100": w,
                "low": lo,
                "high": hi,
                "low_pct": pct(w, hi),
                "high_pct": pct(w, lo),
            }
        )
        if name in ep:
            freq, v1, v2 = ep[name]
            a1, a2 = k0[name, "100"], k0[name, "391"]
            tables["degree0"].append(
                {
                    "mode": name,
                    "usable": name != "2S25",
                    "nu": nu,
                    "nu_EP": freq,
                    "B100": a1,
                    "B100_EP": v1,
                    "B391": a2,
                    "B391_EP": v2,
                    "w100": a1 / a2,
                    "w100_EP": v1 / v2,
                    "w100_pct": pct(a1 / a2, v1 / v2) if name != "2S25" else "",
                }
            )
    for tag in sorted({r["source"] for r in tables["degree2"]}):
        tab = [r for r in tables["degree2"] if r["source"] == tag]
        for key in ("w100_pct", "w200_pct", "B100_pct", "B391_pct"):
            valid = [r for r in tab if r[key] != ""]
            if valid:
                worst = max(valid, key=lambda r: abs(r[key]))
                print(f"{tag:10} {key:12} {len(valid)} {worst['mode']} {worst[key]:+.7f}%")
    write(a.out, tables)


if __name__ == "__main__":
    main()
