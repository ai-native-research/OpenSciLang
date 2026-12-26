"""Fetch public Gaia DR4 rows for the fixed EDR3 member list. No account required.
Python 3.11+ and curl. Sequential, anonymous, one asynchronous job per table.
CC BY 4.0 for this code only, dainuofei and OpenAI Codex (GPT-6).
"""

import argparse
import csv
import hashlib
import io
import re
import subprocess
import time
from pathlib import Path
from urllib.parse import urlencode

TAP = "https://gea.esac.esa.int/tap-server/tap/async"
KEY = "9708adc56dcbadb30f4d3d1a06d060ecb441fc57d0ddda9013fb955fdd032dc3"
XM = """dr3_source_id source_id angular_distance magnitude_difference
proper_motion_propagation probable_match"""
SRC = """source_id ref_epoch ra dec ra_error dec_error parallax parallax_error
pmra pmdec pmra_error pmdec_error parallax_pmra_corr parallax_pmdec_corr pmra_pmdec_corr
phot_g_mean_mag bp_rp ruwe ipd_frac_multi_peak unreliable_astrometry astrometric_params
astrometry_origin winning_source_id_astro g_photometry_origin unreliable_g_photometry blended
tentative_parallax_bias radial_velocity radial_velocity_error radial_velocity_origin
astrometric_matched_transits parallax_over_error solution_id"""
NSS = """source_id solution_type ra dec parallax parallax_error pmra pmdec pmra_error
pmdec_error significance gof flags"""
ASTRO = """source_id ra dec ra_error dec_error parallax parallax_error pmra pmdec
pmra_error pmdec_error parallax_pmra_corr parallax_pmdec_corr pmra_pmdec_corr
astro_pipeline astrometric_params ruwe ipd_frac_multi_peak unreliable_astrometry in_gaia_source"""
JOBS = {
    "cross": ("dr3_neighbourhood", "dr3_source_id", XM),
    "source": ("gaia_source", "source_id", SRC),
    "reverse": ("dr3_neighbourhood", "source_id", XM),
    "astro": ("all_source_astrometry", "source_id", ASTRO),
    "acc": (
        "nss_acceleration_astro",
        "source_id",
        NSS + " acceleration_ra acceleration_dec acceleration_ra_error acceleration_dec_error",
    ),
    "orbit": ("nss_two_body_orbit", "source_id", NSS + " period"),
    "multiple": ("nss_multiple_orbits", "source_id", NSS),
    "old": ("gaia_source", "source_id", "source_id ref_epoch ra dec pmra pmdec phot_g_mean_mag"),
    "resolved": (
        "nss_resolved_pair",
        "source_id",
        "source_id source_id_secondary solution_type flags",
    ),
    "res2": (
        "nss_resolved_pair",
        "source_id_secondary",
        "source_id source_id_secondary solution_type flags",
    ),
    "multi": ("nss_multiplicity", "source_id", "source_id number_of_pairs"),
}


def members(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != KEY:
        raise ValueError("unexpected old input")
    with path.open(encoding="ascii") as f:
        ids = sorted(int(r["source_id" + i]) for r in csv.DictReader(f) for i in "12")
    if len(set(ids)) != 9524:
        raise ValueError("wrong denominator")
    return ids


def curl(url, body=None):
    args = [
        "curl",
        "-q",
        "-sS",
        "--compressed",
        "--fail-with-body",
        "--connect-timeout",
        "25",
        "--max-time",
        "250",
    ]
    if body is not None:
        args += ["--data-binary", "@-"]
    else:
        args += ["--retry", "2", "--retry-delay", "18", "--retry-max-time", "260"]
    r = subprocess.run([*args, url], input=body, capture_output=True, check=False)
    if r.returncode:
        raise RuntimeError((r.returncode, r.stderr[-260:], r.stdout[-310:]))
    return r.stdout.decode("utf8")


def fetch(path, label, sql):
    """Cache the job URL only locally to resume an interrupted transfer."""
    digest = hashlib.sha256(sql.encode("ascii")).hexdigest()[:20]
    tmp = path / (label + "-" + digest + ".job")
    if tmp.exists():
        url = tmp.read_text("ascii").strip()
    else:
        body = urlencode(
            {
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "csv",
                "MAXREC": "100000",
                "PHASE": "RUN",
                "QUERY": sql,
            }
        )
        reply = curl(TAP, body.encode("ascii"))
        if not reply.startswith("Location: "):
            raise RuntimeError(reply[-220:])
        url = reply.splitlines()[0][10:].strip()
    if not re.fullmatch(re.escape(TAP) + "/[A-Za-z0-9-]+", url):
        raise RuntimeError("unexpected job URL")
    if not tmp.exists():
        tmp.write_text(url + "\n", "ascii")
    for i in range(150):
        time.sleep(min(5 + 3 * i, 35))
        phase = curl(url + "/phase").strip()
        if phase == "COMPLETED":
            return curl(url + "/results/result")
        if phase in ("ERROR", "ABORTED"):
            raise RuntimeError(curl(url + "/error")[-450:])
        if phase not in ("QUEUED", "PENDING", "EXECUTING", "RUN", "HELD", "UNKNOWN"):
            raise RuntimeError("unexpected UWS phase " + phase[:150])
    raise TimeoutError("job has not completed, keep directory to resume")


def obtain(path, label, ids):
    table, col, columns = JOBS[label]
    schema = "gaiadr3" if label == "old" else "gaiadr4"
    fields = columns.split()
    sql = f"SELECT {','.join(fields)} FROM {schema}.{table} WHERE {col} IN ({','.join(map(str, ids))})"
    out = path / (label + ".csv")
    print(label, len(ids), "cached" if out.exists() else "requesting", flush=True)
    content = out.read_text(encoding="utf8") if out.exists() else fetch(path, label, sql)
    reader = csv.DictReader(io.StringIO(content))
    if reader.fieldnames != fields:
        raise ValueError((fields, content[:360]))
    rows = list(reader)
    expected = set(ids)
    if len(rows) >= 100000 or any(
        int(r[col]) not in expected or None in r or None in r.values() for r in rows
    ):
        raise ValueError("truncation, wrong key or broken row")
    rows.sort(key=lambda r: tuple(r[k] for k in fields))
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=fields, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    payload = buf.getvalue().encode("utf8")
    if out.exists():
        if out.read_bytes() != payload:
            raise ValueError("unexpected cache, use a fresh directory")
    else:
        with out.open("xb") as f:
            f.write(payload)
    print(label, len(rows), hashlib.sha256(payload).hexdigest(), flush=True)
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pairs", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    path = args.out
    path.mkdir(exist_ok=True, parents=True)
    initial = members(args.pairs)
    cross = obtain(path, "cross", initial)
    new = sorted({int(r["source_id"]) for r in cross})
    reverse = obtain(path, "reverse", new)
    extra = sorted(set(initial) | {int(r["dr3_source_id"]) for r in reverse})
    for name in ("source", "acc", "orbit", "multiple", "multi", "astro", "old", "resolved", "res2"):
        obtain(path, name, extra if name == "old" else new)


if __name__ == "__main__":
    main()
