"""Independent recheck of GW190425 source-frame chirp mass (record legacy-f29af32afa5e).

Usage: python -I recheck.py PATH_TO/posterior_samples.h5
Input: LIGO DCC P2000026-v2 posterior_samples.h5 (not redistributed here).
Needs numpy, scipy, h5py. Writes nothing; prints results and asserts criteria.
"""
import sys

import h5py
import numpy as np
from scipy.integrate import cumulative_trapezoid

C = 299792.458  # km/s


def make_z_of_dl(h0=67.9, om=0.306, zmax=0.3, n=300001):
    """Flat LCDM without radiation. Returns D_L(z) table inverse (Mpc -> z)."""
    z = np.linspace(0.0, zmax, n)
    e = np.sqrt(om * (1 + z) ** 3 + 1 - om)
    dc = C / h0 * cumulative_trapezoid(1 / e, z, initial=0.0)
    dl = (1 + z) * dc
    return lambda d: np.interp(d, dl, z), lambda zz: np.interp(zz, z, dl)


def q(x, p=(0.05, 0.5, 0.95)):
    return np.quantile(x, p)


def summary(x):
    lo, med, hi = q(x)
    return med, med - lo, hi - med


def fmt(t):
    return "%.4f -%.4f +%.4f" % t


def judge_j1(t):
    med, dn, up = t
    return round(med, 2) == 1.44 and round(dn, 2) == 0.02 and round(up, 2) == 0.02


def analyse(mdet, dl, msrc_file, z_file, z_of_dl, label, verbose=True):
    z = z_of_dl(dl)
    msrc = mdet / (1 + z)
    out = {}
    out["file"] = summary(msrc_file)
    out["mine"] = summary(msrc)
    out["maxdiff"] = float(np.max(np.abs(msrc - msrc_file)))
    out["zdiff"] = float(np.max(np.abs(z - z_file)))
    full = q(msrc_file)
    wfull = full[2] - full[0]
    a = np.median(mdet) / (1 + z)          # distance only
    b = mdet / (1 + np.median(z))          # detector-frame mass only
    qa, qb = q(a), q(b)
    out["w_full"], out["w_dist"], out["w_det"] = wfull, qa[2] - qa[0], qb[2] - qb[0]
    qd = q(mdet)
    out["det"] = summary(mdet)
    out["ratio"] = wfull / (qd[2] - qd[0])
    out["corr"] = float(np.corrcoef(mdet, dl)[0, 1])
    # variance shares
    out["var_share_dist"] = np.var(a) / np.var(msrc)
    out["dl"] = summary(dl)
    out["z"] = summary(z_file)
    if verbose:
        print("==", label, "N =", len(mdet))
        print("  detector-frame chirp mass   ", fmt(out["det"]))
        print("  D_L (Mpc)                    %.1f -%.1f +%.1f" % out["dl"])
        print("  redshift (file)              %.4f -%.4f +%.4f" % out["z"])
        print("  M_src from file              ", fmt(out["file"]))
        print("  M_src recomputed             ", fmt(out["mine"]))
        print("  max |recomputed - file| M_src %.2e, z %.2e" % (out["maxdiff"], out["zdiff"]))
        print("  90%% width full %.4f, distance-only %.4f (%.1f%%), det-only %.5f (%.1f%%)"
              % (wfull, out["w_dist"], 100 * out["w_dist"] / wfull, out["w_det"], 100 * out["w_det"] / wfull))
        print("  width ratio source/detector  %.1f ; corr(M_det, D_L) %.3f ; var share of distance-only %.3f"
              % (out["ratio"], out["corr"], out["var_share_dist"]))
    return out


def analytic_mapping(z_of_dl, mdet=1.4873, d=(88.0, 159.0, 228.0), reverse=False):
    zs = z_of_dl(np.array(d))
    m = mdet / (1 + zs)  # decreasing in D_L
    if not reverse:
        return m[1], m[1] - m[2], m[0] - m[1]
    # wrong mapping (N3): treat D_L 5% -> M 5%, i.e. swap the sides
    return m[1], m[0] - m[1], m[1] - m[2]


def main(path):
    z_of_dl, dl_of_z = make_z_of_dl()
    z_lal, _ = make_z_of_dl(67.90, 0.3065)
    print("D_L(z=0.035) = %.2f Mpc (H0 67.9, Om 0.306)" % dl_of_z(0.035))

    # Positive control: synthetic samples with known answer
    rng = np.random.default_rng(1)
    zt = rng.uniform(0.01, 0.06, 200000)
    syn_dl = dl_of_z(zt)
    syn_mdet = 1.4873 + 0.0003 * rng.standard_normal(zt.size)
    syn_src = syn_mdet / (1 + zt)
    o = analyse(syn_mdet, syn_dl, syn_src, zt, z_of_dl, "positive control (synthetic)", verbose=False)
    assert o["maxdiff"] < 1e-6 and o["zdiff"] < 1e-6, o
    print("positive control: recomputation reproduces synthetic source masses, max diff %.1e" % o["maxdiff"])

    f = h5py.File(path, "r")
    results = {}
    for run in ("PhenomPNRT-HS", "PhenomPNRT-LS", "PhenomDNRT-HS", "TaylorF2-HS"):
        s = f[run]["posterior_samples"][()]
        cosmo = f[run]["meta_data"]["meta_data"]["cosmology"][()][0].decode() if "meta_data" in f[run]["meta_data"] else "?"
        print("cosmology tag:", cosmo)
        results[run] = analyse(s["chirp_mass"], s["luminosity_distance"], s["chirp_mass_source"],
                               s["redshift"], z_of_dl, run)
        r2 = analyse(s["chirp_mass"], s["luminosity_distance"], s["chirp_mass_source"],
                     s["redshift"], z_lal, run + " [H0 67.90, Om 0.3065]", verbose=False)
        print("  with Om=0.3065: max |dM_src| %.2e, max |dz| %.2e" % (r2["maxdiff"], r2["zdiff"]))

    hs = results["PhenomPNRT-HS"]
    s = f["PhenomPNRT-HS"]["posterior_samples"][()]
    mdet, dl, mfile, zfile = s["chirp_mass"], s["luminosity_distance"], s["chirp_mass_source"], s["redshift"]

    print("\n== criteria (PhenomPNRT-HS, high-spin column of Table 1)")
    j1 = judge_j1(hs["file"])
    j2 = hs["maxdiff"] < 1e-4
    am = analytic_mapping(z_of_dl)
    j3 = all(abs(a - b) < 0.002 for a, b in zip(am, hs["file"]))
    j4 = hs["w_dist"] >= 0.9 * hs["w_full"] and hs["w_det"] <= 0.1 * hs["w_full"] and 20 <= hs["ratio"] <= 40
    bad = [1.4873 / (1 + x) for x in (0.01, 0.03, 0.04)]
    j5 = (round(bad[1], 2), round(bad[0] - bad[1], 2), round(bad[1] - bad[2], 2))
    print("J1 file quantiles round to 1.44 +-0.02:", j1, fmt(hs["file"]))
    print("J2 recompute vs file < 1e-4:", j2, "%.2e" % hs["maxdiff"])
    print("J3 analytic mapping", fmt(am), "vs samples", fmt(hs["file"]), "->", j3)
    print("J4 distance dominates:", j4)
    print("J5 printed-z propagation median %.2f -%.2f +%.2f" % (j5[0], j5[2], j5[1]),
          "(lower side from z=0.04, upper from z=0.01)")
    print("Table 1 D_L 159 -71 +69 vs samples %.1f -%.1f +%.1f" % hs["dl"])
    print("Table/text z 0.03 -0.02 +0.01 vs samples %.4f -%.4f +%.4f" % hs["z"])
    assert j1 and j2 and j3 and j4

    print("\n== negative controls (each must fail)")
    n1 = summary(mdet * (1 + z_of_dl(dl)))
    print("N1 multiply by (1+z):", fmt(n1), "J1 ->", judge_j1(n1))
    assert not judge_j1(n1)
    zbad, _ = make_z_of_dl(6.79, 0.306, zmax=3.0)
    n2 = float(np.max(np.abs(mdet / (1 + zbad(dl)) - mfile)))
    print("N2 H0 = 6.79: max |dM_src| %.3f, J2 ->" % n2, n2 < 1e-4)
    assert not n2 < 1e-4
    n3 = analytic_mapping(z_of_dl, reverse=True)
    n3ok = all(abs(a - b) < 0.002 for a, b in zip(n3, hs["file"]))
    print("N3 reversed quantile mapping:", fmt(n3), "J3 ->", n3ok,
          "(preset tolerance 0.002 too loose to catch this; see post-hoc check)")
    # post-hoc (added after seeing N3 pass): side-by-side differences
    print("   post-hoc max side difference: correct mapping %.5f, reversed %.5f"
          % (max(abs(a - b) for a, b in zip(am, hs["file"])), max(abs(a - b) for a, b in zip(n3, hs["file"]))))
    print("   z quantiles (5,50,95%%) %.5f %.5f %.5f ; D_L median %.2f Mpc"
          % (*q(zfile), np.median(dl)))
    n4 = summary(mdet + 0.01) [0], summary((mdet + 0.01) / (1 + z_of_dl(dl)))
    print("N4 M_det misread +0.01: M_src", fmt(n4[1]), "J1 ->", judge_j1(n4[1]))
    assert not judge_j1(n4[1])
    # N5: break the M_det-D_L pairing; distance-dominance claim should be insensitive
    perm = np.random.default_rng(2).permutation(len(mdet))
    n5 = summary(mdet[perm] / (1 + z_of_dl(dl)))
    print("N5 shuffled pairing (sensitivity, not a must-fail):", fmt(n5))


if __name__ == "__main__":
    main(sys.argv[1])
