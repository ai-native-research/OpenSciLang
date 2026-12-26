"""Controls, k sweep and u test for the depth term. Usage: python run.py OUTDIR"""
import sys, os, csv
import numpy as np
from depth import *

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
rng = np.random.default_rng(20261227)
log = open(os.path.join(out, "output.txt"), "w", encoding="utf-8")


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    log.write(s + "\n")


RMAX = AU_PER_PC  # 3D separation cap r <= 1 pc for the depth distribution


def xmax_for(s_au, rmax=RMAX):
    return np.sqrt((rmax / s_au) ** 2 - 1)


def kfac(s_au, d_pc, M):
    return d_pc * np.sqrt(M) / (s_au / 1e4) ** 1.5


N = 100_000
# ---------------- 1. controls ----------------
P("== 1. controls (N=%d, s=30 kau, d=50 pc, z ~ beta=1 conditional) ==" % N)
n1 = iso(rng, N); e = tangent_basis(n1, rng)
s = 3e4; d = 50.0
z = s * x_samples(rng, N, 1.0, xmax_for(s))
V = velocities(rng, N, "iso40")
T, ang, nm = spurious(n1, e, s, z, d, V)
E, _, _ = spurious(n1, e, s, 0.0, d, V)
Zv = T - E
P("V=0: max|T| =", np.abs(spurious(n1, e, s, z, d, 0 * V)[0]).max())
P("z=0: max|T(z=0)-E| =", np.abs(spurious(n1, e, s, 0 * z, d, V)[0] - E).max())
own, _, _ = spurious(n1, e, s, z, d, V, own=True)
own0, _, _ = spurious(n1, e, s, 0.0, d, V, own=True)
P("own distances d_i: median |T_own - E_own| / median Z =",
  np.median(np.linalg.norm(own - own0, axis=1)) / np.median(np.linalg.norm(T - E, axis=1)),
  " max|T_own-E_own| =", np.abs(own - own0).max(), " median|E_own|/median|E| =",
  np.median(np.linalg.norm(own0, axis=1)) / np.median(np.linalg.norm(E, axis=1)))
T2, _, _ = spurious(n1, e, s, 2 * z, d, V)
Z1 = np.linalg.norm(Zv, axis=1); Z2 = np.linalg.norm(T2 - E, axis=1)
P("z doubled: median Z2/Z1 =", np.median(Z2 / Z1), " min/max:", (Z2 / Z1).min(), (Z2 / Z1).max())
Tm, _, _ = spurious(n1, e, s, z, d, V, dc="mean")
P("d_c=mean vs d_c=d1: median |Z_mean-Z_d1|/Z_d1 =",
  np.median(np.abs(np.linalg.norm(Tm - E, axis=1) - Z1) / Z1))
# radial V along n1: first-order depth term vanishes
Vr = 40.0 * n1
Tr, _, _ = spurious(n1, e, s, z, d, Vr); Er, _, _ = spurious(n1, e, s, 0.0, d, Vr)
th = s / (d * AU_PER_PC)
P("V along n1 (|V|=40): median Z/(theta*40) =", np.median(np.linalg.norm(Tr - Er, axis=1) / (th * 40)),
  " vs iso40:", np.median(Z1 / (th * 40)))
# first-order formula Z ~ |z|/d * |V_t(n_m)|, convergence in theta
P("first-order Z ~ |z|/d |V_t|: max rel err for theta scaled by:")
for f in [1.0, 0.1, 0.01]:
    ss = s * f; zz = z * f
    T_, _, nm_ = spurious(n1, e, ss, zz, d, V); E_, _, _ = spurious(n1, e, ss, 0.0, d, V)
    Zex = np.linalg.norm(T_ - E_, axis=1)
    Vt = np.linalg.norm(V - np.sum(V * nm_, axis=1, keepdims=True) * nm_, axis=1)
    Zfo = np.abs(zz) / (d * AU_PER_PC) * Vt
    k = np.abs(zz) > 0.05 * ss  # avoid 0/0 at tiny z
    P("   theta=%.3e  median rel err %.2e  max %.2e" % (th * f, np.median(np.abs(Zex - Zfo)[k] / Zfo[k]),
                                                   (np.abs(Zex - Zfo)[k] / Zfo[k]).max()))
# conditional x distribution: analytic vs direct draw
P("x=|z|/s at fixed s: analytic sampler vs direct r^-beta draw (median, 90%):")
for beta in [1.0, 1.6]:
    xa = np.abs(x_samples(rng, 400_000, beta))
    xd = x_direct(rng, beta, n=20_000_000)
    P("   beta=%.1f analytic %.4f %.4f | direct (n=%d) %.4f %.4f" % (beta, np.median(xa), np.quantile(xa, .9),
                                                                 len(xd), np.median(xd), np.quantile(xd, .9)))
P("   exact beta=1 median 1/sqrt(3) = %.4f, 90%%: 0.9/sqrt(1-0.81) = %.4f" % (1 / np.sqrt(3), 0.9 / np.sqrt(0.19)))
vc = vcirc(1.0, 1e4)
P("E k check iso40, z=0: expected 0.5*40*1e4/206264.8/vc(10kau,1Msun)= %.4f" % (0.5 * 40 * 1e4 / AU_PER_PC / vc))

# ---------------- 2. k sweep ----------------
P("\n== 2. k = (ratio to v_c) * d * sqrt(M) / (s/10 kau)^1.5 ; medians and 90%% over N=%d each ==" % N)
rows = []
for model in ["iso40", "gauss25"]:
    for beta in [1.0, 1.6]:
        ks = []
        for s in [5e3, 1e4, 2e4, 3e4, 5e4]:
            for d in [25.0, 50.0, 100.0, 200.0]:
                M = 1.0
                n1 = iso(rng, N); e = tangent_basis(n1, rng)
                z = s * x_samples(rng, N, beta, xmax_for(s)); V = velocities(rng, N, model)
                T, _, _ = spurious(n1, e, s, z, d, V); E, _, _ = spurious(n1, e, s, 0.0, d, V)
                vc = vcirc(M, s); kf = kfac(s, d, M)
                t = np.linalg.norm(T, axis=1) / vc * kf
                ee = np.linalg.norm(E, axis=1) / vc * kf
                zz = np.linalg.norm(T - E, axis=1) / vc * kf
                r = dict(model=model, beta=beta, s_kau=s / 1e3, d_pc=d,
                         kE_med=np.median(ee), kE_90=np.quantile(ee, .9),
                         kZ_med=np.median(zz), kZ_90=np.quantile(zz, .9),
                         kT_med=np.median(t), kT_90=np.quantile(t, .9),
                         frac_Z_gt_E=np.mean(zz > ee))
                rows.append(r); ks.append([r[k] for k in ["kE_med", "kZ_med", "kT_med", "kE_90", "kZ_90", "kT_90", "frac_Z_gt_E"]])
        ks = np.array(ks)
        m = ks.mean(0); sd = ks.std(0) / m
        P("%-7s beta=%.1f  kE med %.3f  kZ med %.3f  kT med %.3f | 90%%: kE %.3f kZ %.3f kT %.3f | P(Z>E) %.3f"
          % (model, beta, *m))
        P("        rel. spread over 20 grid cells:", " ".join("%.4f" % x for x in sd[:6]))
with open(os.path.join(out, "sweep.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader()
    for r in rows:
        w.writerow({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()})

# ---------------- 3. u test with Kepler orbits ----------------
P("\n== 3. u = |dv_sky|/sqrt(GM/s_obs), s_obs in [18,22] kau, M=1, a~a^-1.6 on [2e3,1e5] au, thermal e ==")
P("variants: none = true relative velocity on n_m plane; full = common-distance d1 estimate;")
P("          RVcorr = full minus exact equal-distance term E (as if V_r were known exactly)")
M = 1.0
for model in ["gauss25", "iso40"]:
    for d in [50.0, 100.0, 200.0]:
        res = {k: [] for k in ["none", "full", "RVcorr"]}
        for chunk in range(8):
            n = 1_000_000
            pos, vel, r = orbits(rng, n, M, 2e3, 1e5, 1.6)
            n1 = iso(rng, n)
            zc = np.sum(pos * n1, axis=1)
            sp = pos - zc[:, None] * n1
            s_perp = np.linalg.norm(sp, axis=1)
            keep = (s_perp > 1.6e4) & (s_perp < 2.4e4)
            pos, vel, n1, zc, sp, s_perp = pos[keep], vel[keep], n1[keep], zc[keep], sp[keep], s_perp[keep]
            e = sp / s_perp[:, None]
            V = velocities(rng, len(n1), model)
            d1 = d * AU_PER_PC
            P1 = d1 * n1; P2 = P1 + pos
            dd1 = np.linalg.norm(P1, axis=1, keepdims=True); dd2 = np.linalg.norm(P2, axis=1, keepdims=True)
            m1, m2 = P1 / dd1, P2 / dd2
            V1, V2 = V, V + vel
            mu1 = (V1 - np.sum(V1 * m1, 1, keepdims=True) * m1) / dd1
            mu2 = (V2 - np.sum(V2 * m2, 1, keepdims=True) * m2) / dd2
            nm = unit(m1 + m2)
            dv = dd1 * (mu2 - mu1); dv -= np.sum(dv * nm, 1, keepdims=True) * nm
            s_obs = np.arccos(np.clip(np.sum(m1 * m2, 1), -1, 1)) * dd1[:, 0]
            sel = (s_obs > 1.8e4) & (s_obs < 2.2e4)
            tv = vel - np.sum(vel * nm, 1, keepdims=True) * nm
            Eb, _, _ = spurious(n1, e, s_perp, 0.0, d, V)
            vc = vcirc(M, s_obs)
            res["none"].append((np.linalg.norm(tv, axis=1) / vc)[sel])
            res["full"].append((np.linalg.norm(dv, axis=1) / vc)[sel])
            res["RVcorr"].append((np.linalg.norm(dv - Eb, axis=1) / vc)[sel])
        line = "%-7s d=%5.0f pc " % (model, d)
        for k in ["none", "full", "RVcorr"]:
            u = np.concatenate(res[k])
            line += "| %s: n=%d med %.4f q90 %.4f P(u>1) %.4f P(u>sqrt2) %.5f " % (
                k, len(u), np.median(u), np.quantile(u, .9), np.mean(u > 1), np.mean(u > np.sqrt(2)))
        P(line)
log.close()
