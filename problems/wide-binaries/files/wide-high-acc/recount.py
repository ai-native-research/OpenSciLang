"""Independent, scalar cross-check of both cut flows and every P velocity.

Usage: python -B recount.py DATA OUTPUT    (after run.py)
Reads the two verified files once more, with struct and a small parser for
these exact layouts only. Needs no NumPy or Astropy. Output is recount.json.
dainuofei, with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import collections
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import struct
import sys

FILES = (
    ("main", "all_columns_catalog.fits.gz", "9644d53f056758fb2ab1d3d04a45e25d"),
    ("shift", "all_columns_catalog_shift.fits.gz", "dd34343c5a3947f5db0fbb79b85f4622"),
)
BINS = ("250-500", "500-1000", "1000-1500")


def check(value, what):
    if not value:
        raise ValueError("recount failed: " + what)


def header(f):
    h = {}
    while True:
        block = f.read(2880).decode("ascii")
        check(len(block) == 2880, "header")
        for k in range(0, 2880, 80):
            card = block[k : k + 80]
            name = card[:8].strip()
            if name == "END":
                return h
            if card[8:10] == "= ":
                h[name] = card[10:].split("/")[0].strip().strip("'").strip()


def offsets(f):
    check(header(f)["NAXIS"] == "0", "primary")
    h = header(f)
    fmt = dict(K="q", E="f", D="d", I="h", L="c", A="s")
    readers, off = {}, 0
    for j in range(1, int(h["TFIELDS"]) + 1):
        form = h["TFORM" + str(j)]
        item = struct.Struct(">" + form[:-1] + fmt[form[-1]])
        readers[h["TTYPE" + str(j)]] = off, item.unpack_from
        off += item.size
    check(off == int(h["NAXIS1"]), "row length")
    return readers, off, int(h["NAXIS2"])


def astrometry(get, i):
    ra, dec, a, b, ea, eb, x, y, z = v = tuple(
        get(k + i)
        for k in (
            "ra",
            "dec",
            "pmra",
            "pmdec",
            "pmra_error",
            "pmdec_error",
            "parallax_pmra_corr",
            "parallax_pmdec_corr",
            "pmra_pmdec_corr",
        )
    )
    return (
        all(map(math.isfinite, v))
        and ea > 0
        and eb > 0
        and abs(x) < 1
        and (1 - x * x) * (1 - y * y) > (z - x * y) ** 2
    )


def ms(x):
    coeff = (
        19.10849382,
        -95.44879765,
        214.54030704,
        -219.30493198,
        87.35269064,
        35.52596873,
        -61.88803250,
        34.78644351,
        -10.88510027,
        2.00794707,
        -0.20466398,
        0.00891475,
    )
    return math.fsum(a * x**i for i, a in enumerate(coeff))


def velocity(get, d, s, mags):
    # Forward bearing at 1 and *reversed* return bearing at 2. A complex
    # number has north as real part and east as imaginary part. The two
    # velocities are compared after rotating with these bearings.
    a, b, c, h = [math.radians(get(k)) for k in ("ra1", "dec1", "ra2", "dec2")]

    def toward(delta, lat1, lat2):
        north = math.cos(lat1) * math.sin(lat2) - math.sin(lat1) * math.cos(lat2) * math.cos(delta)
        z = complex(north, math.cos(lat2) * math.sin(delta))
        return z / abs(z)

    v1 = complex(get("pmdec1"), get("pmra1")) / toward(c - a, b, h)
    v2 = complex(get("pmdec2"), get("pmra2")) / (-toward(a - c, h, b))
    dm = abs(v2 - v1)
    # mas/yr -> rad/s; pc -> m; circular normalization in m/s.
    mps = (
        dm * math.radians(1 / 3600000) / (86400 * 365.25) * d * (648000 / math.pi) * 149597870700.0
    )
    mass = sum(
        10 ** math.fsum([3.129, -1.5406 * g, 0.27513 * g**2, -0.021661 * g**3, 0.0005991 * g**4])
        for g in mags
    )
    return mps / math.sqrt(1.32712440018e20 * mass / (s * 149597870700.0))


def parse(path, tag):
    stage = [[0] * 19 for _ in BINS]
    candidates, ids = [], collections.Counter()
    outside = [0, 0, 0]
    with gzip.open(path) as f:
        cols, size, rows = offsets(f)

        def get(name):
            k, unpack = cols[name]
            return unpack(buf, base + k)[0]

        def both(name, test):
            for i in "12":
                val = get(name + i)
                if not (math.isfinite(val) and test(val)):
                    return False
            return True

        for start in range(0, rows, 8192):
            count = min(8192, rows - start)
            buf = f.read(count * size)
            for r in range(count):
                base = r * size
                t = 3600 * get("pairdistance")
                p1, p2 = get("parallax1"), get("parallax2")
                e1, e2 = get("parallax_error1"), get("parallax_error2")
                if not all(math.isfinite(z) and z > 0 for z in (t, p1, p2, e1, e2)):
                    outside[0] += 1
                    continue
                d = 1.0e3 * (e1**2 + e2**2) / (p1 * e2**2 + p2 * e1**2)
                s = d * t
                if s < 250 or s >= 1500:
                    outside[1 if s < 250 else 2] += 1
                    continue
                j = int(s >= 500) + int(s >= 1000)
                a = stage[j]
                a[0] += 1
                pair = get("source_id1"), get("source_id2")
                if min(pair) <= 0 or pair[0] == pair[1]:
                    continue
                a[1] += 1
                if t < 2:
                    continue
                a[2] += 1
                if d > 200:
                    continue
                a[3] += 1
                if not both("parallax_over_error", lambda z: z > 50):
                    continue
                a[4] += 1
                if not both("ruwe", lambda z: 0 < z < 1.2):
                    continue
                a[5] += 1
                if not both("astrometric_params_solved", lambda z: z == 31):
                    continue
                a[6] += 1
                if not both("ipd_frac_multi_peak", lambda z: 0 <= z <= 2):
                    continue
                a[7] += 1
                if not all(astrometry(get, i) for i in "12"):
                    continue
                a[8] += 1
                g = [get("phot_g_mean_mag" + i) + 5 - 5 * math.log10(d) for i in "12"]
                c = [get("bp_rp" + i) for i in "12"]
                if not all(map(math.isfinite, g + c)):
                    continue
                a[9] += 1
                if not both("phot_g_mean_flux_over_error", lambda z: z > 50):
                    continue
                a[10] += 1
                if not all(
                    both("phot_" + k + "_mean_flux_over_error", lambda z: z > 10)
                    for k in ("bp", "rp")
                ):
                    continue
                a[11] += 1
                if any(y > 9.625 + 3.25 * x for x, y in zip(c, g)):
                    continue
                a[12] += 1
                if min(g) < 6.2 or max(g) > 10.8:
                    continue
                a[13] += 1
                if min(c) < 0.8 or max(c) > 4:
                    continue
                a[14] += 1
                if any(abs(y - ms(x)) > 0.6 for x, y in zip(c, g)):
                    continue
                a[15] += 1
                ids.update(pair)
                u = velocity(get, d, s, g) if tag == "main" else None
                candidates.append((pair, j, get("R_chance_align"), start + r + 1, s, u))
        f.read()
    keep = {}
    for pair, j, R, row, s, u in candidates:
        if max(ids[k] for k in pair) != 1:
            continue
        stage[j][16] += 1
        if not math.isfinite(R) or R < 0:
            continue
        stage[j][17] += 1
        if R >= 0.01:
            continue
        stage[j][18] += 1
        keep[pair] = (row, BINS[j], s, u)
    return rows, outside, stage, keep


def run(folder, out):
    result = {}
    with (out / "flow.csv").open() as f:
        flow = list(csv.DictReader(f))
    audit = json.loads((out / "audit.json").read_text())
    for tag, name, target in FILES:
        path = folder / name
        md = hashlib.md5(usedforsecurity=False)
        with path.open("rb") as f:
            for piece in iter(lambda: f.read(1 << 20), b""):
                md.update(piece)
        check(md.hexdigest() == target, name)
        count, outside, stage, keep = parse(path, tag)
        check(count == audit[tag]["rows"], "rows")
        check([audit[tag][k] for k in ("invalid", "below_250", "ge_1500")] == outside, "outside")
        check([int(r[tag]) for r in flow] == sum(stage, []), "flow")
        result[tag] = dict(
            rows=count,
            flow_cells=len(flow),
            outside_cells=len(outside),
            final=len(keep),
            flow_matches=True,
        )
        if tag != "main":
            continue
        ds = du = tail = 0
        expected = len(keep)
        with (out / "pairs.csv").open() as f:
            for row in csv.DictReader(f):
                key = int(row["source_id1"]), int(row["source_id2"])
                num, b, s, u = keep.pop(key)
                check(num == int(row["row1"]) and b == row["bin_au"], "position")
                ds = max(ds, abs(s - float(row["s_au"])))
                du = max(du, abs(u - float(row["u"])))
                tail += int(row["above12"]) != (u > 1.2) or int(row["above_sqrt2"]) != (
                    u > math.sqrt(2)
                )
        check(not keep and ds < 1e-7 and du < 1e-7 and tail == 0, "kinematics")
        result[tag].update(
            compared=expected,
            max_abs_s_au_vs_csv=ds,
            max_abs_u_vs_csv=du,
            mismatched_tail_rows=tail,
        )
    (out / "recount.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(result)


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
