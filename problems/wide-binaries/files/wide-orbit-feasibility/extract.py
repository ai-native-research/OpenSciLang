"""Recreate the fixed subset of Zenodo 4435257 from the Gaia eDR3 catalogue.
Only Python standard library. Adapted header reader from dainuofei, wide-high-acc/recount.py.
CC BY 4.0, see README.md. This is not a generic FITS reader.
"""

import argparse
import csv
import gzip
import hashlib
import math
import struct
from pathlib import Path

HERE = Path(__file__).resolve().parent
LIST = HERE.parent / "wide-high-acc" / "pairs.csv"
KEY = "9708adc56dcbadb30f4d3d1a06d060ecb441fc57d0ddda9013fb955fdd032dc3"
OBS = (
    "ra",
    "dec",
    "ra_error",
    "dec_error",
    "parallax",
    "parallax_error",
    "pmra",
    "pmdec",
    "pmra_error",
    "pmdec_error",
    "parallax_pmra_corr",
    "parallax_pmdec_corr",
    "pmra_pmdec_corr",
    "phot_g_mean_mag",
    "phot_g_mean_flux_over_error",
)
FIELDS = ["row1", "bin_au", "source_id1", "source_id2", "pairdistance"] + [
    name + i for i in "12" for name in OBS
]


def need(ok, text):
    if not ok:
        raise ValueError(text)


def members():
    need(hashlib.sha256(LIST.read_bytes()).hexdigest() == KEY, "wrong pair list")
    with LIST.open(encoding="ascii", newline="") as f:
        x = list(csv.DictReader(f))
    y = {int(r["row1"]): r for r in x}
    need(len(x) == len(y) == 4762, "row identity")
    need(len({r["source_id" + i] for r in x for i in "12"}) == 9524, "reused star")
    return y


def header(f):
    h = {}
    while True:
        block = f.read(2880).decode("ascii")
        need(len(block) == 2880, "header")
        for k in range(0, 2880, 80):
            card = block[k : k + 80]
            name = card[:8].strip()
            if name == "END":
                return h
            if card[8:10] == "= ":
                h[name] = card[10:].split("/")[0].strip().strip("'").strip()


def readers(f):
    need(header(f)["NAXIS"] == "0", "primary")
    h = header(f)
    need(
        (h["XTENSION"], h["NAXIS1"], h["NAXIS2"], h["TFIELDS"])
        == ("BINTABLE", "980", "1817594", "217"),
        "unexpected layout",
    )
    enc = {"K": "q", "E": "f", "D": "d", "I": "h", "L": "c", "A": "s"}
    off = 0
    take = {}
    for j in range(1, 218):
        name = h["TTYPE" + str(j)]
        form = h["TFORM" + str(j)]
        item = struct.Struct(">" + form[:-1] + enc[form[-1]])
        if name in FIELDS[2:]:
            need("TSCAL" + str(j) not in h and "TZERO" + str(j) not in h, name)
            take[name] = off, item.unpack_from
        off += item.size
    need(off == 980 and sorted(take) == sorted(FIELDS[2:]), "reader")
    return take


def extract(path):
    need(path.stat().st_size == 1419826533, "Zenodo v1 size")
    with path.open("rb") as f:
        need(
            hashlib.file_digest(f, "md5").hexdigest() == "9644d53f056758fb2ab1d3d04a45e25d",
            "Zenodo v1 checksum",
        )
    pick = members()
    out = []
    with gzip.open(path, "rb") as f:
        take = readers(f)
        start = f.tell()
        for i, r in sorted(pick.items()):
            f.seek(start + (i - 1) * 980)
            buf = f.read(980)
            x = {k: op(buf, off)[0] for k, (off, op) in take.items()}
            need(all(map(math.isfinite, x.values())), "nonfinite data")
            need(all(x[k] == int(r[k]) for k in ("source_id1", "source_id2")), i)
            need(abs(3600 * x["pairdistance"] - float(r["theta_arcsec"])) < 1e-8, i)
            out.append(dict(row1=i, bin_au=r["bin_au"], **x))
        while f.read(1 << 20):
            pass  # verify trailer as well
    return out


def write(path, out):
    with path.open("x", encoding="ascii", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("fits", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    write(args.out, extract(args.fits))
    print(hashlib.sha256(args.out.read_bytes()).hexdigest(), args.out)
