"""Check the sealed files and reintegrate their curves. Python standard library only.
Optional --repeat DIR compares any complete result subdirectories built there.
CC BY 4.0, dainuofei.
"""

import argparse
import csv
import hashlib
from collections import Counter
from math import fsum, isclose, isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIGEST = "904e84df7414ea3c2c9d42527f534577d0c6e0635745ce9966b356376c54447d"
MODES = ["1S11", "1S12", "1S13", "1S14", "2S15", "2S16", "2S17", "2S25", "3S26"]


def require(test, detail):
    if not test:
        raise ValueError(detail)


def near(x, y, abs_tol=2e-9, rel_tol=2e-10):
    require(isclose(x, y, abs_tol=abs_tol, rel_tol=rel_tol), (x, y))


def seal():
    file = HERE / "BLIND.sha256"
    require(hashlib.sha256(file.read_bytes()).hexdigest() == DIGEST, "manifest changed")
    manifest = file.read_text("utf8").splitlines()
    require(len(manifest) == 19, "incomplete manifest")
    for line in manifest:
        expect, name = line.split()
        require(hashlib.sha256((HERE / name).read_bytes()).hexdigest() == expect, name)
    print("SHA-256 OK  19 sealed files")


def read(file):
    with file.open(encoding="utf8", newline="") as handle:
        return list(csv.DictReader(handle))


def rows(name):
    return read(HERE / (name + ".csv"))


def integrate():
    main = {r["mode"]: r for r in rows("raw/summary")}
    require(list(main) == MODES, "mode list")
    points = rows("raw/kernels")
    terms = ("elastic", "inertia", "dynamic", "contact", "hydro", "inner", "outer")
    results = {}
    check = {(r["mode"], r["s"], r["source"]): r for r in rows("raw/integrals")}
    require(len(points) == 3564 and len(check) == 72, "incomplete data")
    print("mode      nu/uHz      w100       w200     w100(F)    w200(F)   int|K|/int K")
    for mode, r in main.items():
        require(abs(float(r["df_catalog"])) < 0.1, mode)
        if mode != "2S17":
            require(abs(float(r["df_KDR13"])) <= 0.1, mode)
        profile = [p for p in points if p["mode"] == mode]
        require(all(float(p["weight_km"]) > 0 for p in profile), mode)
        for p in profile:
            near(float(p["K2"]), fsum(float(p[t]) for t in terms))
            near(float(p["K2"]), float(p["frozen"]) * float(r["dispersion_factor"]))
        near(fsum(float(p["weight_km"]) for p in profile), 900)
        for d in (100, 200, 391):
            shell = [p for p in profile if 0 < float(p["h_km"]) < d]
            near(fsum(float(p["weight_km"]) for p in shell), d)
            for key in ("K0", "K2", "K2_fluid_equilibrium", "frozen"):
                val = fsum(float(p["weight_km"]) * float(p[key]) for p in shell)
                results[mode, key, d] = val
                if key == "K2":
                    near(val, float(r["B" + str(d)]))
                if key in ("K0", "K2"):
                    row = check[mode, key[-1], str(d)]
                    near(val, float(row["A48"]))
        norm = fsum(float(p["weight_km"]) * abs(float(p["K2"])) for p in shell)
        for d in (100, 200):
            for key in ("K2", "K2_fluid_equilibrium", "frozen"):
                col = f"w{d}" + ("_equilibrium" if key == "K2_fluid_equilibrium" else "")
                near(results[mode, key, d] / results[mode, key, 391], float(r[col]))
        print(
            f"{mode:5} {float(r['nu']):12.6f}",
            *(
                f"{float(r[k]):10.7f}"
                for k in ("w100", "w200", "w100_equilibrium", "w200_equilibrium")
            ),
            f"{norm / results[mode, 'K2', 391]:11.6f}",
        )
    a1 = max(abs(float(r["A48"]) - float(r[key])) for r in check.values() for key in ("A1", "A17"))
    require(a1 < 2e-8, a1)
    print(f"max |A1 or A17 minus A48| = {a1:.4g} uHz")
    radial = rows("raw/radial")
    require(len(radial) == 72, "FD count")
    for r in radial:
        fd = (float(r["plus"]) - float(r["minus"])) / (2 * float(r["eps"]))
        v = float(r["K0"])
        near(fd, float(r["fd"]))
        near(fd, v, abs_tol=1e-4, rel_tol=0.001)
        require(float(r["min_overlap"]) > 0.9999, r["mode"])
        if r["km"] != "global":
            near(v, results[r["mode"], "K0", int(r["km"])])
    for eps in sorted({float(r["eps"]) for r in radial}, reverse=True):
        err = max(abs(float(r["rel"])) for r in radial if float(r["eps"]) == eps)
        print(f"FD  eps={eps:g}   max relative difference = {err:.5g}")
    for r in rows("raw/fluid"):
        mode, src = r["mode"], r["source"]
        val = fsum(float(r[k]) for k in ("free", "fluid", "ocean"))
        direct = float(r["direct"])
        correction = fsum(float(main[mode]["c_" + k]) * float(r[k]) for k in ("minus", "plus"))
        near(val, float(r["free"]) + correction)
        near(val, direct, abs_tol=2e-8)
        if src == "balanced":
            near(direct, float(r["free"]), abs_tol=2e-8)
        else:
            near(val, results[mode, "K2_fluid_equilibrium", int(src)])
    return main


def comparison(main):
    refs = rows("comparison/degree2")
    counts = Counter(r["source"] for r in refs)
    require(counts == {"KW_mean": 8, "SD_print": 9, "SD_60": 9, "GV": 9}, counts)
    for r in refs:
        val = main[r["mode"]]
        for d in (100, 200):
            if d == 200 and r["source"] == "SD_print":
                continue
            w = float(r[f"B{d}_ref"]) / float(r["B391_ref"])
            near(w, float(r[f"w{d}_ref"]))
            delta = 100 * (float(val[f"w{d}"]) / w - 1)
            near(delta, float(r[f"w{d}_pct"]))
            if d == 100:
                require(abs(delta) <= 10, r)
        if r["mode"] == "2S17" and r["source"] == "SD_print":
            require(abs(float(val["nu"]) - float(r["nu_ref"])) <= 0.1, r)
    for tag in counts:
        err = max(abs(float(r["w100_pct"])) for r in refs if r["source"] == tag)
        print(f"{tag:10} n={counts[tag]}  max |w100 relative difference| = {err:.6f}%")
    for r in rows("audit/parts"):
        near(float(r["bulk"]) + float(r["exact_jump"]), float(r["static"]), abs_tol=1e-7)
        if r["s"] == "0" or r["source"] == "balanced":
            near(float(r["mean_shift"]), 0)
    for r in rows("tracking/selection"):
        if float(r["eps"]) == 1e-5:
            near(float(r["overlap"]), float(r["K0"]), rel_tol=1e-5)


def pressure(main):
    points = rows("pressure/mantle")
    work = rows("pressure/work")
    weights = rows("pressure/weights")
    require(
        len(work) == 36 and len(weights) == 9 and len(rows("pressure/angular")) == 45,
        "slip controls",
    )
    for row in weights:
        name = row["mode"]
        terms = [r for r in work if r["mode"] == name]
        vals = {}
        for t in terms:
            near(float(t["pressure_flux"]) + float(t["interface"]), float(t["delta"]))
            near(float(t["delta"]), float(t["solid_form"]))
            near(float(t["delta"]), sum(float(t[k]) for k in ("CMB", "ICB", "seafloor")))
            near(float(t["with_work"]), float(t["fluid"]) + float(t["delta"]))
            if t["source"] == "balanced":
                near(float(t["delta"]), 0)
                continue
            d = int(t["source"])
            vals[d] = fsum(
                float(r["weight_km"]) * float(r["K2_F"])
                for r in points
                if r["mode"] == name and 0 < float(r["h_km"]) < d
            )
            near(float(t["with_work"]), vals[d])
        for d in (100, 200):
            near(vals[d] / vals[391], float(row[f"with_work_{d}"]))
            near(float(main[name][f"w{d}"]), float(row[f"plain_{d}"]))
            near(float(main[name][f"w{d}_equilibrium"]), float(row[f"fluid_{d}"]))
    count = sum(abs(float(r["with_work_100"]) / float(r["plain_100"]) - 1) > 0.1 for r in weights)
    print("Fluid adjustment with pressure work: |change in w100| > 10% in", count, "of 9 modes")


def dispersion(main):
    data = rows("dispersion/residuals")
    modes = MODES + ["1S15", "1S16", "2S14", "3S25"]
    tab = {(r["card"], r["law"], r["mode"]): r for r in data}
    require(len(data) == len(tab) == 117, "dispersion count")
    for (card, law, n), r in tab.items():
        require(n in modes and card in ("CIG", "CIG7", "EMC"), (n, card))
        require(law in ("linear", "iso", "eta" if card == "CIG" else "shared"), law)
        v = float(r["nu"])
        base = tab[card, "linear", n]
        near(v - float(r["ref"]), float(r["residual"]))
        near(v - float(r["catalog"]), float(r["catalog_residual"]))
        near(v - float(base["nu"]), float(r["shift"]))
        require(r["ref"] == tab["CIG", "linear", n]["ref"], n)
        require(float(r["overlap"]) > 0.999, n)
        near(float(r["radial391"]), float(r["fd391"]), rel_tol=1e-5)
        if card == "CIG" and n in main:
            if law == "linear":
                for key in ("w100", "w200", "nu"):
                    near(float(main[n][key]), float(r[key]))
            if law == "iso":
                for key in ("w100", "w200"):
                    require(abs(float(r[key]) / float(main[n][key]) - 1) < 0.00024, n)

    eight = [n for n in MODES if n != "2S17"]
    extra = modes[-4:]
    print("linear minus alternative, mean squared error (microHz^2), allowing rounding")
    for card, law in (
        ("CIG", "iso"),
        ("CIG7", "iso"),
        ("CIG7", "shared"),
        ("EMC", "iso"),
        ("EMC", "shared"),
    ):
        for group, expected in ((eight, 1), (extra, -1), (eight + extra, None)):
            pairs = [
                (float(tab[card, "linear", n]["residual"]), float(tab[card, law, n]["residual"]))
                for n in group
            ]
            size = len(pairs)
            d = fsum((x - y) * (x + y) for x, y in pairs) / size
            rad = 0.01 * fsum(abs(x - y) for x, y in pairs) / size
            if expected is not None:
                require(expected * d > rad, (card, law, size, d, rad))
            if group == eight + extra:
                if card == "CIG" or law == "shared":
                    require(d > rad, (card, law))
                elif card == "CIG7":
                    require(d < -rad, (card, law))
                else:
                    require(abs(d) < rad, (card, law))
            print(f"{card:4} {law:6} n={size:2} [{d - rad:+.9f},{d + rad:+.9f}]")


def repeat(folder):
    # Scientific agreement, no requirement of binary identity across LAPACK builds.
    count = 0
    for name in ("raw", "comparison", "audit", "tracking", "pressure", "dispersion"):
        src = folder / name
        if not src.is_dir():
            continue
        for expected in sorted((HERE / name).glob("*.csv")):
            got = src / expected.name
            for i, (r, s) in enumerate(zip(read(expected), read(got), strict=True), 2):
                require(r.keys() == s.keys(), got)
                for key, val in r.items():
                    if s[key] == val:
                        continue
                    try:
                        x, y = float(val), float(s[key])
                    except ValueError as e:
                        raise ValueError((got, i, key, val, s[key])) from e
                    require(
                        isfinite(y) and isclose(x, y, abs_tol=2e-6, rel_tol=3e-7),
                        (got, i, key, val, s[key]),
                    )
            count += 1
    require(count > 0, "No recognised output directory to compare.")
    print(f"Repeat OK  {count} CSV files")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeat", type=Path)
    args = parser.parse_args()
    seal()
    main = integrate()
    comparison(main)
    pressure(main)
    dispersion(main)
    if args.repeat:
        repeat(args.repeat)
    print("All checks passed.")
