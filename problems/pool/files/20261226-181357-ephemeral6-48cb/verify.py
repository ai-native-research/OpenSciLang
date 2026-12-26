"""Independent recomputation for legacy-1a3be4525251 (Liu, Gao, Li 2024, Appl. Sci. 14, 3673).
Written from the paper's Eqs. (3), (6), (7), (9); does not reuse the original record's code.
Figure readings (pixel-calibrated, see fig readers) are entered as constants below."""
LA, LW = 0.02, 0.6           # W/(m C), Sec. 3.1
N = 0.45                     # Sec. 4

def f(s, A, B):              # Eq. (6)
    return s / (A * s + B)

def mptc(n, dry, A, B, s, la=LA, lw=LW):   # Eq. (7); Sr=0 branch equals general branch at s=0
    assert 0 < n < 1 and 0 <= s <= 1 and dry > 0 and B > 0 and A >= 0
    return (1 - n) * (dry + f(s, A, B)) + n * s * lw + n * (1 - s) * la

def dry_from_meas(lam, n, la=LA):           # Eq. (3)
    return (lam - n * la) / (1 - n)

FIG8 = (1.60, 0.177, 0.175)
FIG5 = {"PS14-H": (0.25, 0.12), "Sample A": (0.25, 0.05), "Silica": (0.20, 0.07), "Quartzite": (0.24, 0.09)}
# pixel readings (this work)
FIG4_MAX_043_048 = 0.530     # No.41 marker at n=0.430
FIG4_MAX_ALL = 0.880         # No.41 marker at n=0.350
FIG8_DRY_CIRCLE = (0.888, 0.896)   # bbox centre, ink centroid of hollow circle at Sr=0
FIG8_DRY_TRI = (1.606, 1.637)      # ink centroid, bbox centre of filled triangle at Sr=0
FIG5_DRY = {"Sample A": 0.73, "Silica": 0.63, "Quartzite": 0.55, "PS14-H": 0.80}  # from curve back-out

rel = lambda a, b: abs(a - b) / abs(b)
ok = lambda cond: "PASS" if cond else "FAIL"

lam0, lam1 = mptc(N, *FIG8, 0.0), mptc(N, *FIG8, 1.0)
print(f"C1 Eq.(7) with Fig.8 params: lambda(0)={lam0:.4f} lambda(1)={lam1:.4f}  "
      f"{ok(rel(lam0,0.889)<=0.005 and rel(lam1,2.713)<=0.005)} vs record 0.889/2.713")
lam_015 = mptc(N, *FIG8, 0.015)
inv4 = (1 - N) * 1.60 + N * 0.015 * LW + N * (1 - 0.015) * LA
print(f"   Eq.(7) model at Sr=0.015 (with f term): {lam_015:.4f}; measured value implied if lambda_es=1.60 came from "
      f"Eq.(4) at Sr=0.015: {inv4:.4f}; from Eq.(3) treating it as dry: {lam0:.4f}")
print(f"C2 Fig.8 hollow circle at Sr=0 read {FIG8_DRY_CIRCLE} -> "
      f"{ok(all(abs(v-lam0)<=0.03 for v in FIG8_DRY_CIRCLE))}; filled triangle {FIG8_DRY_TRI} vs 1.60 "
      f"{ok(all(abs(v-1.60)<=0.05 for v in FIG8_DRY_TRI))}")
print(f"   Eq.(3) positive control: dry_from_meas(lambda(0))={dry_from_meas(lam0, N):.4f} (should be 1.6000)")
lam4 = mptc(N, 0.49, 1, 1, 0); lam4b = mptc(N, FIG4_MAX_043_048, 1, 1, 0)
print(f"C3 record: Fig.4 max at n 0.43-0.48 ~0.49; this work reads {FIG4_MAX_043_048:.3f} "
      f"(diff {FIG4_MAX_043_048-0.49:+.3f}, tolerance 0.03 -> {ok(abs(FIG4_MAX_043_048-0.49)<=0.03)})")
print(f"   dry lambda via Eq.(9) form: 0.49 -> {lam4:.4f} (ratio {lam0/lam4:.2f}); "
      f"0.53 -> {lam4b:.4f} (ratio {lam0/lam4b:.2f}); 1.60/0.53={1.60/FIG4_MAX_043_048:.2f}, 1.60/0.88={1.60/FIG4_MAX_ALL:.2f}")
print(f"   1.60 exceeds every Fig.4 point: {ok(1.60 > FIG4_MAX_ALL)}")
fs = {k: f(0.015, *v) for k, v in {**FIG5, "Fig8": FIG8[1:]}.items()}
print("C4 f(0.015):", {k: round(v, 3) for k, v in fs.items()},
      f"max={max(fs.values()):.3f} < gap 1.60-0.53={1.60-FIG4_MAX_043_048:.2f}: {ok(max(fs.values()) < 1.60-FIG4_MAX_043_048)}")
print(f"   B needed with A=0 to add 1.60-0.49 at Sr=0.015: {0.015/(1.60-0.49):.4f}; with 0.53: {0.015/(1.60-0.53):.4f}")
print(f"   Sample A from 0.49 at Sr=0.015: lambda={mptc(N, 0.49, 0.25, 0.05, 0.015):.4f} (record 0.436)")
print("C5 Fig.5 implied dry from curves:", FIG5_DRY, "-> max", max(FIG5_DRY.values()), "<< 1.60")
for k, (A, B) in FIG5.items():
    print(f"   {k}: 1/(A+B)={1/(A+B):.3f}")
print(f"   Fig8: 1/(A+B)={1/(FIG8[1]+FIG8[2]):.3f}; lambda_es(1)={FIG8[0]+1/(FIG8[1]+FIG8[2]):.3f}")

# External cross-check (not in the paper): Johansen (1975) dry-soil formula, rho_d in kg/m^3
rho_d = 14.5e3 / 9.81
lam_j = (0.135 * rho_d + 64.7) / (2700 - 0.947 * rho_d)
print(f"X Johansen dry soil at gamma_d=14.5 kN/m3 (rho_d={rho_d:.0f}): {lam_j:.3f}; "
      f"n from rho_s=2.65: {1-rho_d/2650:.3f}; Fig.8 implied dry 0.889 is {lam0/lam_j:.1f}x")

print("\nNegative controls (error injection) - each should FAIL the 0.889/2.713 match:")
inj = {
    "dry=0.49 instead of 1.60": dict(n=N, dry=0.49, A=.177, B=.175),
    "A,B swapped": dict(n=N, dry=1.60, A=.175, B=.177),
    "n=0.55": dict(n=0.55, dry=1.60, A=.177, B=.175),
    "lambda_w/lambda_a swapped": dict(n=N, dry=1.60, A=.177, B=.175, la=LW, lw=LA),
    "A,B = Sample A": dict(n=N, dry=1.60, A=.25, B=.05),
}
for name, kw in inj.items():
    kw0 = dict(kw); a0 = mptc(s=0.0, **kw0); a1 = mptc(s=1.0, **kw0)
    match = rel(a0, 0.889) <= 0.005 and rel(a1, 2.713) <= 0.005
    print(f"  {name:28s} lambda(0)={a0:.4f} lambda(1)={a1:.4f} match={match} -> control {'OK' if not match else 'NOT DETECTED'}")
# input-domain negative controls
for bad in [dict(n=0, dry=1.6, A=.2, B=.1, s=.5), dict(n=N, dry=1.6, A=.2, B=0, s=.5), dict(n=N, dry=1.6, A=.2, B=.1, s=1.2)]:
    try:
        mptc(**bad); print("  domain control NOT DETECTED", bad)
    except AssertionError:
        print("  domain control OK (rejected)", bad)

# Fig.5 reader controls: red (Sample A) curve heights read at Sr=0.30/0.95 by fig5_curves.py
y03, y095 = 3.128, 4.032
for name, (A, B) in {"Sample A (printed, positive)": (0.25, 0.05), "Silica params (negative)": (0.20, 0.07),
                     "PS14-H params (negative)": (0.25, 0.12)}.items():
    d1, d2 = y03 - f(0.30, A, B), y095 - f(0.95, A, B)
    print(f"  Fig.5 red curve with {name:30s}: implied dry {d1:.3f} / {d2:.3f}, spread {abs(d1-d2):.3f} "
          f"-> {'consistent' if abs(d1-d2) < 0.03 else 'inconsistent'}")
print("  Note: Fig.8 A<->B swap (0.177/0.175) changes f by <=0.008 over Sr in [0,1]; endpoints test only A+B,"
      " so that injected error is below the resolution of both the formula check and the pixel reading.")
