"""Controls, cross-checks and parameter sweep for perspective.py. Seed 20261227."""
import csv
import sys
import numpy as np
from perspective import (measures, pair, iso_unit, theta_rad, vcirc_kms, east_north,
                         bensby_velocities, A_G, unit)

SEED = 20261227
rng = np.random.default_rng(SEED)
out = sys.argv[1] if len(sys.argv) > 1 else "."
log = open(f"{out}/output.txt", "w", encoding="utf-8")


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    log.write(s + "\n")


# ---------------------------------------------------------------- 1. examples from the question
p("== 1. worked examples (exact) ==")
for s_au, d_pc, M in [(1e4, 100, 1.5), (3e4, 50, 1.5)]:
    th = theta_rad(s_au, d_pc)
    n1 = np.array([[1.0, 0.0, 0.0]])
    # place star 2 at angle th in the x-y plane (separation direction = y)
    n2 = np.array([[np.cos(th), np.sin(th), 0.0]])
    vc = vcirc_kms(M, s_au)
    for label, V in [("V along line of sight", [40, 0, 0]),
                     ("V along separation", [0, 40, 0]),
                     ("V normal to plane", [0, 0, 40])]:
        D1, D2, D3, A1, A2 = measures(n1, n2, np.array([V], float))
        p(f"s={s_au:.0f} au d={d_pc} pc M={M}: theta={th:.6e} rad vc={vc:.5f} km/s | {label}: "
          f"D1={D1[0]:.6f} D2={D2[0]:.6f} km/s D1/vc={D1[0]/vc:.4f} D2/vc={D2[0]/vc:.4f}")

# ---------------------------------------------------------------- 2. controls
p("\n== 2. controls (random geometry, 10^5 draws) ==")
N = 100000
n1 = iso_unit(rng, N)
psi = rng.uniform(0, 2 * np.pi, N)
th = np.full(N, theta_rad(2e4, 100))
n2 = pair(n1, psi, th)
V0 = np.zeros((N, 3))
D = measures(n1, n2, V0)
p("V=0: max D1, D2, D3 =", [float(np.max(x)) for x in D[:3]])
w = unit(np.cross(n1, n2))
Vperp = 40 * w
D = measures(n1, n2, Vperp)
p("V normal to plane(n1,n2), |V|=40: max D1 =", float(np.max(D[0])), " max D2 =", float(np.max(D[1])),
  " (D3 median, not a control:", float(np.median(D[2])), ")")
Viso = 40 * iso_unit(rng, N)
for t in [1e-4, 1e-3, 1e-2]:
    thA = np.full(N, t)
    a = measures(n1, pair(n1, psi, thA), Viso)
    b = measures(n1, pair(n1, psi, 2 * thA), Viso)
    r1 = b[0] / a[0]
    r2 = b[1] / a[1]
    rel1 = np.abs(a[0] / a[3] - 1)
    rel2 = np.abs(a[1] / a[4] - 1)
    p(f"theta={t:g}: D1(2th)/D1(th) median={np.median(r1):.6f} min={r1.min():.6f} max={r1.max():.6f}; "
      f"D2 ratio median={np.median(r2):.6f}; |exact/first-order-1| D1 max={rel1.max():.3e}, "
      f"D2 median={np.median(rel2):.3e} p99={np.quantile(rel2, .99):.3e}")
# analytic isotropic check: D1/(theta V) = sqrt(1-u^2), u~U(-1,1): median sqrt(.75), p90 = sqrt(1-0.1^2)
t = theta_rad(1e4, 100)
a = measures(n1, pair(n1, psi, np.full(N, t)), Viso)
f1 = a[0] / (t * 40)
f2 = a[1] / (t * 40)
p(f"isotropic |V|=40: D1/(theta V) median={np.median(f1):.4f} (analytic {np.sqrt(.75):.4f}), "
  f"p90={np.quantile(f1, .9):.4f} (analytic {np.sqrt(1-.01):.4f}); "
  f"D2/(theta V) median={np.median(f2):.4f} (analytic 0.5), p90={np.quantile(f2, .9):.4f} (analytic 0.9)")
f3 = a[2] / (t * 40)
p(f"D3/(theta V) median={np.median(f3):.4f} p90={np.quantile(f3, .9):.4f} p99={np.quantile(f3, .99):.4f}")

# ---------------------------------------------------------------- 3. astropy cross-check of D3 and D1
p("\n== 3. astropy cross-check (2000 random pairs, theta from s=30 kau, d=50 pc) ==")
try:
    import astropy
    import astropy.units as u
    from astropy.coordinates import SkyCoord, CartesianRepresentation, CartesianDifferential, ICRS
    M2 = 2000
    i = np.arange(M2)
    d = 50.0
    tt = np.full(M2, theta_rad(3e4, d))
    nn1, nn2, VV = n1[i], pair(n1[i], psi[i], tt), Viso[i]
    res = measures(nn1, nn2, VV)

    def pm(n):
        rep = CartesianRepresentation((n * d).T * u.pc,
                                      differentials=CartesianDifferential(VV.T * u.km / u.s))
        c = SkyCoord(ICRS(rep))
        k = 4.740470463533348  # km/s per (mas/yr * kpc)
        return (np.c_[c.pm_ra_cosdec.to_value(u.mas / u.yr), c.pm_dec.to_value(u.mas / u.yr)]
                * k * d / 1000.0, c)

    c1, s1 = pm(nn1)
    c2, s2 = pm(nn2)
    D3a = np.linalg.norm(c1 - c2, axis=1)
    sep = s1.separation(s2).to_value(u.rad)
    p("astropy", astropy.__version__, ": max|D3_numpy - D3_astropy| =", float(np.max(np.abs(res[2] - D3a))),
      "km/s; max|theta_astropy/theta-1| =", float(np.max(np.abs(sep / tt - 1))))
    # D1 via astropy: tangential vector = V minus radial part using astropy-derived directions
    xyz1 = s1.cartesian.xyz.value.T
    xyz1 = xyz1 / np.linalg.norm(xyz1, axis=1, keepdims=True)
    p("max|n1_astropy - n1| =", float(np.max(np.abs(xyz1 - nn1))))
    # Galactic matrix check
    g = SkyCoord(ICRS(CartesianRepresentation(nn1.T))).galactic.cartesian.xyz.value.T
    p("max|A_G n - astropy galactic| =", float(np.max(np.abs(nn1 @ A_G.T - g))))
except Exception as ex:  # pragma: no cover
    p("astropy check failed:", repr(ex))

# ---------------------------------------------------------------- 4. sweep
p("\n== 4. sweep: ratio D/v_c, 20000 draws per cell (geometry and V redrawn per cell) ==")
S = [1e3, 2e3, 5e3, 1e4, 2e4, 3e4, 5e4]
DD = [10, 25, 50, 100, 150, 250]
MM = [0.5, 1.0, 1.5, 2.0]
cases = {
    "a_iso40": lambda n: 40 * iso_unit(rng, n),
    "b_thin": lambda n: bensby_velocities(rng, n, ["thin"]),
    "b_mix": lambda n: bensby_velocities(rng, n, ["thin", "thick", "halo"]),
}
K = 20000
rows = []
for cname, gen in cases.items():
    for s_au in S:
        for d_pc in DD:
            for M in MM:
                nn1 = iso_unit(rng, K)
                ps = rng.uniform(0, 2 * np.pi, K)
                th = np.full(K, theta_rad(s_au, d_pc))
                VV = gen(K)
                D1, D2, D3, _, _ = measures(nn1, pair(nn1, ps, th), VV)
                vc = vcirc_kms(M, s_au)
                row = {"case": cname, "s_au": s_au, "d_pc": d_pc, "M_sun": M, "vc_kms": vc,
                       "theta_rad": th[0]}
                for nm, Dx in [("D1", D1), ("D2", D2), ("D3", D3)]:
                    r = Dx / vc
                    row[nm + "_med"] = np.median(r)
                    row[nm + "_p90"] = np.quantile(r, 0.9)
                rows.append(row)
keys = list(rows[0])
with open(f"{out}/sweep.csv", "w", newline="", encoding="utf-8") as f:
    wtr = csv.DictWriter(f, keys)
    wtr.writeheader()
    for r in rows:
        wtr.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
p("wrote sweep.csv with", len(rows), "rows")

# summary tables for M=1.0 (D1, D2 medians) and speed scale of each case
for cname, gen in cases.items():
    sp = np.linalg.norm(gen(200000), axis=1)
    p(f"\ncase {cname}: |V| median={np.median(sp):.2f} km/s, p90={np.quantile(sp, .9):.2f}")
    for nm in ["D1_med", "D1_p90", "D2_med", "D3_med"]:
        p(f"  {nm} (M=1.0), rows s/kau, cols d/pc = {DD}")
        for s_au in S:
            vals = [r[nm] for r in rows if r["case"] == cname and r["s_au"] == s_au and r["M_sun"] == 1.0]
            flag = ["**" if v > 0.10 else ("*" if v > 0.05 else "") for v in vals]
            p(f"   {s_au/1e3:5.0f} " + " ".join(f"{v:8.4f}{fl:2s}" for v, fl in zip(vals, flag)))
    # where median crosses 5% and 10% for M=1 (D1)
p("\n(* median > 5%, ** median > 10%)")
log.close()
