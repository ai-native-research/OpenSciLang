"""Zenodo 4435257 v1: streaming input, both cut flows and pair identities.

dainuofei, with OpenAI Codex (GPT-6), CC BY 4.0. See README.md.
Archive constants and the fixed-width FITS approach follow dainuofei,
wide-shift-audit/audit.py. No archive is modified or redistributed.
"""

import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.stats import chi2


ARCHIVE = {
    "main": (
        "all_columns_catalog.fits.gz",
        1419826533,
        "9644d53f056758fb2ab1d3d04a45e25d",
        1817594,
        217,
        980,
    ),
    "shift": (
        "all_columns_catalog_shift.fits.gz",
        354073286,
        "dd34343c5a3947f5db0fbb79b85f4622",
        517993,
        201,
        852,
    ),
}
# Internal names map to pairs of FITS fields with suffixes 1 and 2.
FIELDS = dict(
    id="source_id",
    ra="ra",
    dec="dec",
    p="parallax",
    ep="parallax_error",
    psn="parallax_over_error",
    a="pmra",
    b="pmdec",
    ea="pmra_error",
    eb="pmdec_error",
    pa="parallax_pmra_corr",
    pb="parallax_pmdec_corr",
    ab="pmra_pmdec_corr",
    ru="ruwe",
    sol="astrometric_params_solved",
    ipd="ipd_frac_multi_peak",
    G="phot_g_mean_mag",
    color="bp_rp",
    fg="phot_g_mean_flux_over_error",
    fb="phot_bp_mean_flux_over_error",
    fr="phot_rp_mean_flux_over_error",
)
EDGES = np.array([250.0, 500.0, 1000.0, 1500.0])
BINS = ("250-500", "500-1000", "1000-1500")
# Jao et al. 2023, arXiv:2304.14452 Table 6, MS column. Ascending powers.
MS = [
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
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def select(x, mask):
    return {k: v[mask] for k, v in x.items()}


def rng(*stream):
    return np.random.default_rng(np.random.SeedSequence([20261226, *stream]))


def write(out, name, rows):
    def number(x):
        if isinstance(x, (float, np.floating)):
            return format(x, ".12g") if np.isfinite(x) else ""
        return x

    with (out / (name + ".csv")).open("w", encoding="utf-8", newline="") as f:
        for i, row in enumerate(rows):
            if i == 0:
                header = list(row)
                writer = csv.writer(f, lineterminator="\n")
                writer.writerow(header)
            require(list(row) == header, "inconsistent columns in " + name)
            writer.writerow([number(v) for v in row.values()])


def dump(out, name, obj):
    def convert(x):
        if isinstance(x, (np.integer, np.floating, np.bool_)):
            return x.item()
        raise TypeError(type(x))

    with (out / (name + ".json")).open("w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, sort_keys=True, allow_nan=False, default=convert)
        f.write("\n")


def authenticate(folder):
    meta = {}
    here = Path(__file__).resolve().parent
    p = hashlib.sha256((here / "plan.md").read_bytes()).hexdigest()
    require(p == (here / "freeze.txt").read_text().splitlines()[1].split()[1], "plan digest")
    for tag, (name, nbytes, expected, n, nf, width) in ARCHIVE.items():
        path = folder / name
        require(path.stat().st_size == nbytes, name + " size")
        md5, sha = hashlib.md5(usedforsecurity=False), hashlib.sha256()
        with path.open("rb") as f:
            for buf in iter(lambda: f.read(1 << 20), b""):
                md5.update(buf)
                sha.update(buf)
        require(md5.hexdigest() == expected, name + " checksum")
        meta[tag] = dict(
            file=name,
            bytes=nbytes,
            md5=expected,
            sha256=sha.hexdigest(),
            nrows=n,
            ncols=nf,
            bytes_per_row=width,
        )
    return meta


def chunks(folder, tag, names, step=16384):
    name, _, _, n, nf, width = ARCHIVE[tag]
    with gzip.open(folder / name) as f:
        prim, h = fits.Header.fromfile(f), fits.Header.fromfile(f)
        require(
            prim["NAXIS"] == 0
            and h["XTENSION"] == "BINTABLE"
            and h["PCOUNT"] == 0
            and (h["NAXIS2"], h["TFIELDS"], h["NAXIS1"]) == (n, nf, width),
            name,
        )
        cols = fits.BinTableHDU.fromstring(h.tostring().encode("ascii")).columns
        names[tag] = set(cols.names)
        dt = cols.dtype.newbyteorder(">")
        require(dt.itemsize == width and dt["source_id1"] == dt["source_id2"] == ">i8", name)
        used = [v + j for v in FIELDS.values() for j in "12"]
        for k in used + ["pairdistance", "binary_type", "R_chance_align"]:
            c = cols[k]
            require(
                c.null is None
                and c.bscale is None
                and c.bzero is None
                and dt[k].kind in ("S" if k == "binary_type" else "if"),
                k,
            )
        for start in range(0, n, step):
            nr = min(n - start, step)
            buf = np.frombuffer(f.read(nr * width), dt, count=nr)
            x = {
                k: np.stack([buf[v + j] for j in "12"], axis=1).astype(
                    np.int64 if k == "id" else np.float64
                )
                for k, v in FIELDS.items()
            }
            x.update(
                theta=3600.0 * buf["pairdistance"],
                R=buf["R_chance_align"].astype(float),
                kind=buf["binary_type"].copy(),
                row=start + 1 + np.arange(nr),
            )
            yield x
        require(len(f.read()) < 2880, "unexpected trailing data")


def parallax(p, ep):
    w = 1 / ep**2
    return (p * w).sum(axis=-1) / w.sum(axis=-1)


def bin_id(s):
    return np.searchsorted(EDGES, s, side="right") - 1


def absolute(G, plx):
    return G + 5 * np.log10(plx[..., None] / 100.0)


def locus(c):
    # mask before evaluating the published polynomial
    return np.polynomial.polynomial.polyval(np.where((c >= 0.8) & (c <= 4), c, np.nan), MS)


def checks(x):
    def both(t):
        return t.all(axis=1)

    def finite(*keys):
        return np.logical_and.reduce([both(np.isfinite(x[k])) for k in keys])

    yield "distinct_positive_ids", both(x["id"] > 0) & (x["id"][:, 0] != x["id"][:, 1])
    yield "theta_ge2", x["theta"] >= 2
    yield "d_le200", x["d"] <= 200
    yield "parallax_snr_gt50", finite("psn") & both(x["psn"] > 50)
    yield "ruwe_0_to_1.2_open", both((x["ru"] > 0) & (x["ru"] < 1.2))
    yield "solved_31", both(x["sol"] == 31)
    yield "ipd_0_to_2_closed", both((x["ipd"] >= 0) & (x["ipd"] <= 2))
    t, u, v = x["pa"], x["pb"], x["ab"]
    det = 1 - t * t - u * u - v * v + 2 * t * u * v
    yield (
        "astrometry",
        (
            finite("ra", "dec", "a", "b", "ea", "eb", "pa", "pb", "ab")
            & both(
                (x["ea"] > 0)
                & (x["eb"] > 0)
                & (det > 0)
                & (abs(t) < 1)
                & (abs(u) < 1)
                & (abs(v) < 1)
            )
        ),
    )
    yield "G_and_color", finite("G", "color")
    yield "G_snr_gt50", finite("fg") & both(x["fg"] > 50)
    yield "BP_RP_snr_gt10", finite("fb", "fr") & both((x["fb"] > 10) & (x["fr"] > 10))
    c, mg = x["color"], x["mg"]
    yield "non_WD", both(mg <= 3.25 * c + 9.625)
    yield "MG_6.2_to_10.8", both((mg >= 6.2) & (mg <= 10.8))
    yield "color_0.8_to_4", both((c >= 0.8) & (c <= 4))
    yield "MS_band_0.6", both(abs(mg - locus(c)) <= 0.6)


def disjoint(ids):
    _, inv, counts = np.unique(ids.ravel(), return_inverse=True, return_counts=True)
    return (counts[inv].reshape(-1, 2) == 1).all(axis=1)


def keys(ids):
    return np.sort(ids, axis=1)


def fingerprint(a):
    k = keys(a)
    k = k[np.lexsort((k[:, 1], k[:, 0]))].astype("<i8")
    return hashlib.sha256(k.tobytes()).hexdigest()


def record_ids(a):
    k = keys(a)
    repeat = (k[:, 0] == k[:, 1]).sum()
    k = k[np.lexsort((k[:, 1], k[:, 0]))]
    same = np.all(k[1:] == k[:-1], axis=1).sum()
    vals, counts = np.unique(a, return_counts=True)
    return dict(
        n=len(a),
        unique_stars=len(vals),
        stars_repeated=(counts > 1).sum(),
        extra_star_slots=a.size - len(vals),
        self_pairs=repeat,
        extra_pairs=same,
        sha256_sorted_pairs=hashlib.sha256(k.astype("<i8").tobytes()).hexdigest(),
    )


def overlap(a, b):
    pair = np.dtype([("low", "i8"), ("high", "i8")])
    return dict(
        stars=len(np.intersect1d(a, b)),
        pairs=len(np.intersect1d(keys(a).view(pair), keys(b).view(pair))),
    )


def variants(c):
    r = c["R"]
    p = (r >= 0) & (r < 0.01)
    return dict(
        C=np.ones(len(r), bool),
        R10=(r >= 0) & (r < 0.1),
        P=p,
        near=p & (c["d"] <= 100),
        strict=p
        & (c["theta"] >= 4)
        & (c["ru"] < 1.1).all(axis=1)
        & (abs(c["mg"] - locus(c["color"])) <= 0.35).all(axis=1),
    )


def tally(b):
    return np.bincount(b, minlength=3)


def scan(folder, tag, names):
    count, sample = {}, []
    all_ids = np.empty((ARCHIVE[tag][3], 2), np.int64)
    outside = dict(
        rows=0,
        invalid=0,
        below_250=0,
        ge_1500=0,
        nonfinite_R=0,
        negative_R=0,
        R_zero=0,
        R_above_1=0,
    )
    for x in chunks(folder, tag, names):
        n = len(x["theta"])
        start = outside["rows"]
        all_ids[start : start + n] = x["id"]
        r = x["R"]
        outside["rows"] += n
        outside["nonfinite_R"] += (~np.isfinite(r)).sum()
        outside["negative_R"] += (r < 0).sum()
        outside["R_zero"] += (r == 0).sum()
        outside["R_above_1"] += (r > 1).sum()
        ok = np.isfinite(x["theta"]) & (x["theta"] > 0)
        for k in ("p", "ep"):
            ok &= ((x[k] > 0) & np.isfinite(x[k])).all(axis=1)
        outside["invalid"] += (~ok).sum()
        use = np.flatnonzero(ok)
        p = parallax(x["p"][use], x["ep"][use])
        d = 1000.0 / p
        s = x["theta"][use] * d
        b = bin_id(s)
        outside["below_250"] += (b < 0).sum()
        outside["ge_1500"] += (b >= 3).sum()
        m = (b >= 0) & (b < 3)
        y = select(x, use[m])
        y.update(plx=p[m], d=d[m], s=s[m], bin=b[m], mg=absolute(y["G"], p[m]))
        alive = np.ones(m.sum(), bool)
        count["in_bin"] = count.get("in_bin", 0) + tally(y["bin"])
        for label, keep in checks(y):
            alive &= keep
            count[label] = count.get(label, 0) + tally(y["bin"][alive])
        sample.append(select(y, alive))
    require(
        outside["rows"]
        == (outside["invalid"] + outside["below_250"] + outside["ge_1500"] + count["in_bin"].sum())
        == len(all_ids),
        "denominator",
    )
    z = {k: np.concatenate([y[k] for y in sample]) for k in sample[0]}
    c = select(z, disjoint(z["id"]))
    p = select(c, variants(c)["P"])
    count["disjoint_C"] = tally(c["bin"])
    count["valid_R"] = tally(c["bin"][np.isfinite(c["R"]) & (c["R"] >= 0)])
    count["R_lt_0.01_P"] = tally(p["bin"])
    require(np.all(np.diff(np.array(list(count.values())), axis=0) <= 0), "nested counts")
    require(len(np.unique(c["id"])) == 2 * len(c["id"]), "repeated star in C")

    def info(x):
        kind, n = np.unique(x["kind"], return_counts=True)
        return dict(
            **record_ids(x["id"]),
            binary_types={k.decode(): v for k, v in zip(kind, n)},
            sha256_by_bin={b: fingerprint(x["id"][x["bin"] == j]) for j, b in enumerate(BINS)},
        )

    summary = dict(
        **outside,
        in_range=count["in_bin"].sum(),
        raw=record_ids(all_ids),
        before_disjoint=info(z),
        C=info(c),
        P=info(p),
    )
    print(tag, "C =", count["disjoint_C"], "P =", count["R_lt_0.01_P"], flush=True)
    return summary, all_ids, count, c


def poisson_ref(m, k):
    if m == 0:
        return dict(ratio=None, low95=None, high95=None)
    return dict(
        ratio=k / m,
        low95=chi2.ppf(0.025, 2 * k) / (2 * m) if k else 0.0,
        high95=chi2.ppf(0.975, 2 * k + 2) / (2 * m),
    )


def census(folder, out):
    meta = authenticate(folder)
    names, keys_all, flows, rows, z = {}, {}, {}, [], {}
    for tag in ARCHIVE:
        summary, keys_all[tag], flows[tag], z[tag] = scan(folder, tag, names)
        meta[tag].update(summary)
    meta["only_main"] = sorted(names["main"] - names["shift"])
    meta["only_shift"] = sorted(names["shift"] - names["main"])
    meta["shared_raw"] = overlap(*keys_all.values())
    del keys_all
    m, t = z.values()
    for group in ("C", "P"):
        meta["shared_" + group] = overlap(m["id"][variants(m)[group]], t["id"][variants(t)[group]])
    for j, b in enumerate(BINS):
        prev_m = prev_s = None
        for k in flows["main"]:
            cm, cs = flows["main"][k][j], flows["shift"][k][j]
            rows.append(
                dict(
                    bin_au=b,
                    step=k,
                    main=cm,
                    shift=cs,
                    lost_main=prev_m - cm if prev_m is not None else None,
                    lost_shift=prev_s - cs if prev_s is not None else None,
                    **poisson_ref(cm, cs),
                )
            )
            prev_m, prev_s = cm, cs
    write(out, "flow", rows)
    dump(out, "audit", meta)
    return m, t
