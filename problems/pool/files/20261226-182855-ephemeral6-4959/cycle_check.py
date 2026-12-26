"""Independent consistency check of Strimaitis et al. (2022) Table 3 and Section 3 cycling summary.

Values transcribed by hand from the published HTML version (Processes 10(11) 2190, Section 3,
paragraph on the 10,000 cycle test, and Table 3). Pure Python 3.9+, no network, no input files.
"""
import random
from fractions import Fraction as F

# name: first, last, retention %, mean, SD, slope (1e-5 mAh/g per cycle), intercept, R2
PUB = {
    "ACE": ("12.6", "10.1", "80", "10.8", "0.77", "-4.28", "10.98", "0.027"),
    "M1": ("11.4", "8.2", "71", "10.6", "1.05", "-29.4", "12.04", "0.688"),
    "M2": ("12.8", "9.9", "78", "10.6", "1.37", "-40.8", "12.60", "0.782"),
    "M3": ("14.7", "11.4", "78", "12.3", "0.95", "-23.1", "13.42", "0.526"),
}
N_MAX = 10000


def interval(s):
    d = len(s.partition(".")[2])
    h = F(1, 2 * 10 ** d)
    return (F(s) - h, F(s) + h)


def overlap(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def grid_stats(xs):
    """Return mean, sample variance, population variance of a list of x (exact)."""
    n = len(xs)
    m = F(sum(xs), n)
    sxx = sum((F(x) - m) ** 2 for x in xs)
    return m, sxx / (n - 1), sxx / n


def grid_equal(n):
    """n equally spaced points covering 0..10000 inclusive (closed form)."""
    d = F(N_MAX, n - 1)
    return F(N_MAX, 2), d * d * n * (n + 1) / 12, d * d * (n * n - 1) / 12


def summary_intervals(fields):
    iv = [interval(s) for s in fields]
    b_lo, b_hi = iv[5][0] / 100000, iv[5][1] / 100000
    babs = sorted([abs(b_lo), abs(b_hi)])
    return {"first": iv[0], "last": iv[1], "ret": iv[2], "mean": iv[3], "sd": iv[4],
            "b": (b_lo, b_hi), "babs": babs, "a": iv[6], "r2": iv[7]}


def r2_range(S, varx):
    """R2 = b^2 varx / s^2 interval (valid when regression and SD use the same points
    and the same divisor convention is applied to both)."""
    (bl, bh), (sl, sh) = S["babs"], S["sd"]
    return (bl * bl * varx / (sh * sh), bh * bh * varx / (sl * sl))


def mean_range(S, xbar):
    (al, ah), (bl, bh) = S["a"], S["b"]
    return (al + bl * xbar, ah + bh * xbar)


def feasible(S, xbar, varx):
    r = r2_range(S, varx)
    return overlap(r, S["r2"]) and overlap(mean_range(S, xbar), S["mean"]), r


def main():
    S = {k: summary_intervals(v) for k, v in PUB.items()}

    print("== 1. retention vs first/last ==")
    for k, v in PUB.items():
        c = 100 * F(v[1]) / F(v[0])
        lo = 100 * S[k]["last"][0] / S[k]["first"][1]
        hi = 100 * S[k]["last"][1] / S[k]["first"][0]
        print(f"{k}: centre {float(c):.3f}%  reachable [{float(lo):.3f}, {float(hi):.3f}]  "
              f"printed {v[2]}%  centre-rounds-to-printed={round(float(c)) == int(v[2])}  "
              f"reachable={overlap((lo, hi), S[k]['ret'])}")

    print("== 2. dense grids ==")
    dense = {"1..10000": (F(10001, 2), F(10000 * 10001, 12), F(10000 ** 2 - 1, 12)),
             "0..10000": grid_equal(10001)}
    for g, (m, vs, vp) in dense.items():
        for k in S:
            ok_s, r_s = feasible(S[k], m, vs)
            ok_p, r_p = feasible(S[k], m, vp)
            mr = mean_range(S[k], m)
            print(f"{g} {k}: R2 sample-SD [{float(r_s[0]):.5f},{float(r_s[1]):.5f}] "
                  f"printed [{float(S[k]['r2'][0]):.4f},{float(S[k]['r2'][1]):.4f}] ok={ok_s}; "
                  f"pop-SD ok={ok_p}; mean [{float(mr[0]):.4f},{float(mr[1]):.4f}] "
                  f"in {tuple(float(t) for t in S[k]['mean'])}")

    print("== 3. required SD of x if all else printed centre ==")
    for k, v in PUB.items():
        b = F(v[5]) / 100000
        req = F(v[7]) * F(v[4]) ** 2 / (b * b)
        print(f"{k}: required var_x = {float(req):.4e}  sd_x = {float(req) ** 0.5:.1f}  "
              f"(dense 1..10000 sd_x = {(10000 * 10001 / 12) ** 0.5:.1f})")

    print("== 4. equally spaced grids over 0..10000, n points ==")
    for label, idx in (("sample SD", 1), ("population SD", 2)):
        sets = {}
        for k in S:
            sets[k] = [n for n in range(3, 10002) if feasible(S[k], *[grid_equal(n)[0], grid_equal(n)[idx]])[0]]
        common = sorted(set.intersection(*[set(v) for v in sets.values()]))
        for k, v in sets.items():
            print(f"  {label} {k}: feasible n = {compress(v)}")
        print(f"  {label} common n = {compress(common)}  51 in common: {51 in common}")

    print("== 5. 'every k cycles' grids ==")
    ks = [d for d in range(1, 10001) if 10000 % d == 0 and d <= 1000]
    for start in ("k..10000", "1,k..10000", "0,k..10000"):
        row = []
        for kk in ks:
            xs = list(range(kk, 10001, kk))
            if start == "1,k..10000" and kk > 1:
                xs = [1] + xs
            if start == "0,k..10000":
                xs = [0] + xs
            if len(xs) < 3:
                continue
            m, vs, vp = grid_stats(xs)
            ok_s = all(feasible(S[k], m, vs)[0] for k in S)
            ok_p = all(feasible(S[k], m, vp)[0] for k in S)
            if ok_s or ok_p:
                row.append(f"k={kk}(n={len(xs)};{'S' if ok_s else ''}{'P' if ok_p else ''})")
        print(f"  {start}: all four feasible for {row}")

    print("== 7. scatter about the trend line, s*sqrt(1-R2) (same n-1 divisor) ==")
    for k in S:
        (sl, sh), (rl, rh) = S[k]["sd"], S[k]["r2"]
        print(f"  {k}: [{float(sl) * float(1 - rh) ** 0.5:.4f}, {float(sh) * float(1 - rl) ** 0.5:.4f}] mAh/g")

    controls(S)


def compress(v):
    if not v:
        return "none"
    out, s, p = [], v[0], v[0]
    for x in v[1:]:
        if x == p + 1:
            p = x
            continue
        out.append(f"{s}-{p}" if s != p else f"{s}")
        s = p = x
    out.append(f"{s}-{p}" if s != p else f"{s}")
    return ",".join(out)


def stats(xs, ys_reg, ys_sd):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys_reg) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys_reg))
    syy = sum((y - my) ** 2 for y in ys_reg)
    b = sxy / sxx
    a = my - b * mx
    r2 = sxy * sxy / (sxx * syy)
    m2 = sum(ys_sd) / n
    sd = (sum((y - m2) ** 2 for y in ys_sd) / (n - 1)) ** 0.5
    return m2, sd, b, a, r2


def rounded_summary(m, sd, b, a, r2):
    # same displayed precision as the paper
    f = (f"{m:.1f}", f"{sd:.2f}", f"{b * 1e5:.{1 if abs(b * 1e5) >= 10 else 2}f}", f"{a:.2f}", f"{r2:.3f}")
    S = {"mean": interval(f[0]), "sd": interval(f[1]), "a": interval(f[3]), "r2": interval(f[4])}
    bl, bh = interval(f[2])
    S["b"] = (bl / 100000, bh / 100000)
    S["babs"] = sorted([abs(S["b"][0]), abs(S["b"][1])])
    return S, f


def controls(S):
    print("== 6. controls ==")
    rng = random.Random(20261227)
    # positive control 1: true n = 51 equally spaced, consistent sample
    xs = [round(i * 200) for i in range(51)]
    ys = [12.0 - 2.5e-4 * x + rng.gauss(0, 0.6) for x in xs]
    Sx, f = rounded_summary(*stats(xs, ys, ys))
    n_ok = [n for n in range(3, 10002) if feasible(Sx, grid_equal(n)[0], grid_equal(n)[1])[0]]
    print(f"  positive n=51: printed {f}; feasible n = {compress(n_ok)}; 51 accepted: {51 in n_ok}")
    assert 51 in n_ok
    # positive control 2: true dense 1..10000, consistent sample
    xd = list(range(1, 10001))
    yd = [12.0 - 2.5e-4 * x + rng.gauss(0, 0.7) for x in xd]
    Sd, f = rounded_summary(*stats(xd, yd, yd))
    ok = feasible(Sd, F(10001, 2), F(10000 * 10001, 12))[0]
    print(f"  positive dense: printed {f}; dense accepted: {ok}")
    assert ok
    # negative control a: regression on a 100-point moving average, SD on raw data
    w = 100
    sm = [sum(yd[max(0, i - w // 2):i + w // 2]) / len(yd[max(0, i - w // 2):i + w // 2]) for i in range(len(yd))]
    Sn, f = rounded_summary(*stats(xd, sm, yd))
    ok = feasible(Sn, F(10001, 2), F(10000 * 10001, 12))[0]
    print(f"  negative (trend on smoothed, SD on raw): printed {f}; dense accepted: {ok}")
    assert not ok
    # negative control b: swap published R2 of ACE and M1
    T = {k: dict(v) for k, v in S.items()}
    T["ACE"]["r2"], T["M1"]["r2"] = S["M1"]["r2"], S["ACE"]["r2"]
    m, vs, _ = grid_equal(51)
    print(f"  negative (R2 ACE<->M1 swapped) at n=51: ACE ok={feasible(T['ACE'], m, vs)[0]}, "
          f"M1 ok={feasible(T['M1'], m, vs)[0]}")
    assert not feasible(T["ACE"], m, vs)[0] and not feasible(T["M1"], m, vs)[0]
    print("all controls passed")


if __name__ == "__main__":
    main()
