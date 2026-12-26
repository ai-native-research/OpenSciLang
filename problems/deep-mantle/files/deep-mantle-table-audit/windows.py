"""Mass-weighted, conditional TX2011 reconstructions in nested windows.
No observed kernels, re-fitting or assumed observation errors. See README.md.
By dainuofei, CC BY 4.0.
"""
import argparse
import csv
from dataclasses import dataclass
from itertools import product
from pathlib import Path

import netCDF4
import numpy as np
from layers import check, mass, quad, verified

TX = "25acb7c43040867cf1a6c71f4e645aa029494227d268a225e15541c5f8b69da8"
LABELS = ("Africa", "Pacific", "Union")
NAMES = ("S10", "F10V1", "F10V2")
BASE = np.array([.4, 1., .8])  # C_LLM in %, Richards et al. S3, rows 4-6
TOP = np.array([.6, 0., .2])
RU, RB = .4, .1
WINDOWS = (191, 350, 391, 480, 2000/3, 891)
CUT = -.65


@dataclass
class Grid:
    edges: np.ndarray      # h ascending (km above CMB), one more than the number of blocks
    v: np.ndarray          # [block, latitude, longitude], % wrt TX2011_ref
    lat: np.ndarray
    lon: np.ndarray

    def areas(self, offset=0):
        edges = np.r_[-90, (self.lat[1:]+self.lat[:-1])/2, 90]
        band = np.diff(np.sin(np.deg2rad(edges)))/2
        area = np.broadcast_to(band[:, None]/len(self.lon), self.v.shape[1:])
        africa = (self.lon >= -80+offset) & (self.lon < 100+offset)
        out = np.stack([area*africa, area*~africa, area])
        check(np.max(abs(out.sum(axis=(1, 2)) - [.5, .5, 1])) < 1e-12, "solid angles")
        return out


def load(path):
    with netCDF4.Dataset(verified(path, TX), "r") as ds:
        check("TX2011_ref" in ds.summary and ds["dvs"].units == "%", "velocity reference")
        z, lat, lon, v = [np.asarray(np.ma.filled(ds[k][:], np.nan), dtype=np.float64)
                          for k in ("depth", "latitude", "longitude", "dvs")]
    check(v.shape == (100, 89, 180) and np.isfinite(v).all(), "grid mask or shape")
    check(np.array_equal(lat, np.arange(-88, 90, 2)) and np.array_equal(lon, np.arange(-178, 182, 2)),
          "grid centres")
    check(z[-1] == 2890 and np.all(np.diff(z) > 0), "depth samples")
    # Merge identical maps, cut the bottom layer at h=0, extend z=2890 by 1 km.
    levels = np.flatnonzero(z >= 2000)[::-1]
    grids = v[levels]
    moves = 1 + np.flatnonzero(np.any(grids[1:] != grids[:-1], axis=(1, 2)))
    upper, lower = z[levels[moves]], z[levels[moves-1]]
    check(np.all(lower-upper == 1), "velocity jump sampling")
    edges = np.r_[0, 2891-(lower+upper)/2, 891]
    check(np.array_equal(edges, [0, 240.5, 390.5, 540.5, 690.5, 840.5, 891]), "map edges")
    return Grid(edges, grids[np.r_[0, moves]], lat, lon)


def refinement(grid, n):
    # Midpoint quadrature on a finer grid of a *different*, bilinear field.
    # Cyclic longitude, constant extrapolation from ±88° to the poles.
    lat = -90 + (np.arange(90*n)+.5)*(2/n)
    lon = -180 + (np.arange(180*n)+.5)*(2/n)
    z = ((lat+88)/2).clip(0, 88)
    j = np.minimum(z.astype(int), 87)
    s = (z-j)[:, None]
    x = ((lon+178)/2) % 180
    i = x.astype(int)
    t = x-i
    v = grid.v[:, j]*(1-s) + grid.v[:, j+1]*s
    return Grid(grid.edges, v[:, :, i]*(1-t) + v[:, :, (i+1) % 180]*t, lat, lon)


def layers(grid):
    # The composition interface h=191 lies within a constant velocity block.
    edges = np.unique(np.r_[grid.edges, 191.])
    for lo, hi in zip(edges, edges[1:]):
        j = np.searchsorted(grid.edges, lo, side="right")-1
        yield lo, hi, j, hi <= 191


def slices(grid, cutoff=CUT, mode="raw", offset=0):
    """Per unit radial mass: columns D, D*T, D*B, D*U and 3 direct numerators."""
    areas = grid.areas(offset)
    globe = areas[2]
    result = []
    for idx, (lo, hi, j, basal) in enumerate(layers(grid)):
        v = grid.v[j]
        mean = (v*globe).sum()
        selector = {"raw": v, "fixed": grid.v[0], "centered": v-mean}[mode]
        inside = selector < (cutoff if np.isscalar(cutoff) else cutoff[idx])
        w = areas*inside
        den = w.sum(axis=(1, 2))
        check(np.all(den > 0) and den[2] < 1, "empty or global mask")
        speed = RB if basal else RU
        thermal = speed*((w*v).sum(axis=(1, 2))-den*mean)
        comp = den*(1-den[2])
        blank = np.zeros(3)
        terms = [den, thermal, comp if basal else blank, blank if basal else comp]
        for b, u in zip(BASE, TOP):
            # Separate direct calculation: form each uncentred map then subtract
            # its global area mean. Keep both sides of the mask until this step.
            field = speed*v+(b if basal else u)*inside
            field -= (field*globe).sum()
            check(abs((field*globe).sum()) < 1e-12, "nonzero global mean")
            terms.append((field*w).sum(axis=(1, 2)))
        q = np.stack(terms, axis=1)
        check(np.max(abs(q[0]+q[1]-q[2])) < 1e-12, "sector sum")
        result.append((lo, hi, q))
    return result


def integrate(parts, h, uniform=False):
    check(0 < h <= 891, "outside the two S3 layers")
    return sum(float(mass(lo, min(hi, h), uniform))*q
               for lo, hi, q in parts if h > lo)


def summary(total):
    check(np.min(total[:, 0]) > 0, "zero denominator")
    terms = total[:, 1:4]/total[:, :1]
    direct = total[:, 4:]/total[:, :1]
    affine = terms[:, :1] + terms[:, 1:2]*BASE + terms[:, 2:3]*(1-BASE)
    check(np.max(abs(affine-direct)) < 2e-12, "affine vs direct")
    return terms, direct


def roots(parts, region, weights):
    # Within each subinterval the unnormalised expression varies linearly
    # in integrated radial mass. Its endpoints suffice to bracket every root.
    result = []
    prev = 0.
    for lo, hi, q in parts:
        value = q[region] @ weights
        end = prev + float(mass(lo, hi))*value
        if prev*end < 0:
            left, right = lo, hi
            for _ in range(48):
                mid = (left+right)/2
                if prev*(prev + quad(lo, mid)*value) <= 0:
                    right = mid
                else:
                    left = mid
            root = (left+right)/2
            check(abs(integrate(parts, root)[region] @ weights) <
                  integrate(parts, root)[region, 0]*1e-11, "bad root")
            result.append(root)
        elif end == 0:
            check(value != 0, "interval of roots")
            result.append(hi)
        prev = end
    return result


def threshold_stats(grid):
    # For strict v<cut, equality at a velocity gives the pre-jump mask.
    # The upper endpoint supplies the last one. No interpolation between masks.
    values = grid.v
    events = np.unique(values[(values >= -.8) & (values < -.5)])
    cuts = np.r_[events, -.5]
    area = grid.areas().reshape(3, -1)
    rows = []
    for _, _, j, bottom in layers(grid):
        v = values[j].ravel()
        order = np.argsort(v, kind="stable")
        counts = np.searchsorted(v[order], cuts, side="left")
        check(counts.min() > 0, "empty mask")
        p = np.cumsum(area[:, order], axis=1)[:, counts-1].T
        pv = np.cumsum((area*v)[:, order], axis=1)[:, counts-1].T
        check(np.all(p > 0) and np.max(p[:, 2]) < 1, "empty sector or global mask")
        thermal = (RB if bottom else RU)*(pv - p*np.sum(area[2]*v))
        comp = p*(1-p[:, 2:3])
        zero = np.zeros_like(p)
        rows.append(np.stack([p, thermal, comp if bottom else zero,
                              zero if bottom else comp], axis=-1))
    return cuts, np.stack(rows)


def corner_weights(grid, h, uniform=False):
    weights = []
    for shift in product((-.5, .5), repeat=len(grid.edges)-2):
        edges = np.minimum(np.r_[0, 191, grid.edges[1:-1]+shift, 891], h)
        weights.append([quad(a, b, uniform) for a, b in zip(edges, edges[1:])])
    return np.array(weights)


def envelopes(grid, cuts, coeffs):
    """Extrema of signed *numerators* with a depth-dependent global cutoff.
    Each envelope refers to a single region and parameter row at a time.
    """
    n = coeffs[..., 1:2]+coeffs[..., 2:3]*BASE+coeffs[..., 3:4]*TOP
    check(np.min(n[0]) > 0 and np.max(n[1:, :, :, 1:]) < 0, "basal or upper signs")
    masses = corner_weights(grid, 891)
    for i, region in enumerate(LABELS):
        for j, name in enumerate(NAMES):
            for which, arg in (("min", np.argmin), ("max", np.argmax)):
                # Select the extremal cut independently in each radial interval.
                ix = arg(n[:, :, i, j], axis=1)
                val = n[np.arange(7), ix, i, j]
                den = coeffs[np.arange(7), ix, i, 0]
                # At a movable boundary extend the more favourable neighbour.
                choose = arg(np.stack((val[1:-1], val[2:])), axis=0)
                edges = np.r_[0, 191, grid.edges[1:-1]+.5-choose, 891]
                parts = [(lo, hi, np.array([[d, a]]))
                         for lo, hi, d, a in zip(edges, edges[1:], den, val)]
                cross = roots(parts, 0, [0, 1])
                # Independent check at the top of the interval over all corners.
                corners = masses @ val
                check(abs(corners[arg(corners)]-integrate(parts, 891)[0, 1]) <
                      1e-12*float(mass(0, 891)), "boundary extremum")
                # Verify the selected jump sides using direct grid integration.
                trial = Grid(np.delete(edges, 1), grid.v, grid.lat, grid.lon)
                witness = slices(trial, cuts[ix])
                direct = [q[i, 4+j] for _, _, q in witness]
                check(np.max(abs(np.array(direct)-val)) < 1e-12, "unattained envelope")
                print("variable cut", region, name, which, "zero km:",
                      ",".join(f"{x:.5f}" for x in cross) or "none")


def test_window(grid, coeffs):
    """Sharp bounds on the ratio at a post hoc diagnostic height, per sector.
    For positive denominator d compare n/d to q by minimizing/maximizing n-qd.
    """
    w = corner_weights(grid, 480)
    n = coeffs[..., 1:2]+coeffs[..., 2:3]*BASE+coeffs[..., 3:4]*TOP
    d = coeffs[..., :1]
    for f in (np.min, np.max):
        lo, hi = np.full((3, 3), -2.), np.full((3, 3), 2.)
        check(np.all(abs(n) < 2*d), "bound bracket")
        for _ in range(39):
            mid = (lo+hi)/2
            # Per slice each region and model has its own worst-case witness.
            excess = f(n-mid*d, axis=1)
            residual = f(np.tensordot(w, excess, axes=1), axis=0)
            lo, hi = np.where(residual > 0, mid, lo), np.where(residual > 0, hi, mid)
        check(np.max(hi[0, 1:]) < -.010 and np.min(lo[1, 1:]) > .015, "480-km signs")
        print("H=480 variable-cut", f.__name__, "(AF/Pacific/Union x S10/F10V1/F10V2)")
        print(np.round((lo+hi)/2, 7))


def rescale_velocity(grid, cuts, coeffs):
    """Vary v and redraw the nominal mask. No independent cutoff variation."""
    sums = np.tensordot(corner_weights(grid, 480), coeffs, axes=1)
    # v*a < CUT iff v < CUT/a. At every jump, equality belongs to the
    # smaller mask. Include both one-sided limits to get conservative bounds.
    right = CUT/cuts
    left = np.r_[CUT/-.8, right[:-1]]
    take = (right >= .9) & (left <= 1.1)
    selected = sums[:, take, :2]
    thermal = selected[..., 1:2]
    check(np.max(thermal) < 0, "amplitude slope")
    comp = selected[..., 2:3]*BASE[1:]+selected[..., 3:4]*TOP[1:]
    start = np.maximum(left[take], .9)[None, :, None, None]
    end = np.minimum(right[take], 1.1)[None, :, None, None]
    high = ((thermal*start+comp)/selected[..., :1])[:, :, 0].max(axis=(0, 1))
    low = ((thermal*end+comp)/selected[..., :1])[:, :, 1].min(axis=(0, 1))
    check(np.max(high) < -.0017 and np.min(low) > .0114, "amplitude envelope")
    print("H=480 velocity x[0.90,1.10] AF max", high, "Pacific min", low)
    for a in (.85, .9, 1.1, 1.15):
        other = Grid(grid.edges, grid.v*a, grid.lat, grid.lon)
        direct = summary(integrate(slices(other), 480))[1][:2, 1:]
        i = np.searchsorted(right, a, side="left")
        weights = [quad(lo, min(hi, 480)) if lo < 480 else 0. for lo, hi, *_ in layers(grid)]
        q = np.tensordot(weights, coeffs[:, i, :2], axes=1)
        pred = (a*q[:, 1:2]+q[:, 2:3]*BASE[1:]+q[:, 3:4]*TOP[1:])/q[:, :1]
        check(np.max(abs(pred-direct)) < 3e-12, "rescaled mask")
        print("H=480 scaled velocity, nominal boundaries", a, np.round(direct, 7))


def bounds(grid, base):
    # For any fixed mask family, moving each map boundary partitions mass
    # between two neighbours. The resulting means are linear-fractional in
    # cumulative boundary masses with strictly positive denominators.
    # At H=191,391,891 none of the 1-km intervals straddles H in its interior.
    cuts, coeffs = threshold_stats(grid)
    print("Distinct nested mask sets in [-0.80,-0.50]:", len(cuts))
    nominal = np.searchsorted(cuts, CUT, side="left")
    for h in (191, 391, 891):
        def evaluate(edges, height=h):
            pts = np.minimum(np.r_[0, 191, edges, 891], height)
            weights = np.array([float(mass(x, y)) for x, y in zip(pts, pts[1:])])
            m = np.tensordot(weights, coeffs, axes=1)
            return ((m[:, :, 1:2]+m[:, :, 2:3]*BASE+m[:, :, 3:4]*TOP)/m[:, :, :1])

        edges = grid.edges[1:-1]
        nominal_curve = evaluate(edges)
        # Compare the cumulative-sum method to direct 2D summation at independent cuts.
        for t in (-.8, -.739, CUT, -.513, -.5):
            row = nominal_curve[np.searchsorted(cuts, t, side="left")]
            test = summary(integrate(base if t == CUT else slices(grid, t), h))[1]
            check(np.max(abs(row-test)) < 5e-12, "sorted sweep vs direct")
        low, high = nominal_curve.min(axis=0), nominal_curve.max(axis=0)
        for move in product((-.5, .5), repeat=len(edges)):
            extreme = evaluate(edges + move)
            low = np.minimum(low, extreme.min(axis=0))
            high = np.maximum(high, extreme.max(axis=0))
        print(f"H={h} joint envelope, rows AF/Pacific/Union, columns S10 F10V1 F10V2")
        for i, label in enumerate(LABELS):
            print(label, *(f"[{x:+.7f},{y:+.7f}]" for x, y in zip(low[i], high[i])))
        if h == 891:
            print("H=891 b* by sector:", *[f"{x:.7f}" for x in
                  (.4+.6*nominal_curve[nominal, :, 0] /
                   (nominal_curve[nominal, :, 0]-nominal_curve[nominal, :, 1]))])
    envelopes(grid, cuts, coeffs)
    test_window(grid, coeffs)
    rescale_velocity(grid, cuts, coeffs)


def meaning_of_c(grid, parts):
    """Same global mean. Test a change of normalization and a change of contrast."""
    areas = grid.areas()
    for scenario in ("additive", "multiplicative", "inside"):
        num, den = np.zeros((3, 3)), np.zeros(3)
        for lo, hi, j, basal in layers(grid):
            if lo >= 480:
                break
            weight = quad(lo, min(hi, 480))
            v = grid.v[j]
            mask = v < CUT
            f = (mask*areas[2]).sum()
            den += weight*(mask*areas).sum(axis=(1, 2))
            for k, c in enumerate(BASE if basal else TOP):
                contrast = c/(1-f) if scenario == "inside" else c
                raw = (RB if basal else RU)*v+contrast*mask
                mean = (raw*areas[2]).sum()
                delta = raw-mean
                if scenario == "multiplicative":
                    delta /= 1+mean/100
                check(abs((delta*areas[2]).sum()) < 1e-12, "alternative global mean")
                num[:, k] += weight*(delta*areas*mask).sum(axis=(1, 2))
        pred = num/den[:, None]
        print("H=480", scenario, np.round(pred, 7))
        if scenario == "additive":
            check(np.max(abs(summary(integrate(parts, 480))[1]-pred)) < 1e-12, "nominal convention")
        if scenario == "inside":
            check(np.all(pred > 0), "contrast counterexample")


def show_examples(grid, parts):
    def report(name, pp, uniform=False):
        for h in (391, 480, 891):
            _, delta = summary(integrate(pp, h, uniform))
            print(f"{name:12} H={h}", " / ".join(
                " ".join(f"{x:+.6f}" for x in row) for row in delta))

    print("Additional tests: rows AF / Pacific / Union; each S10 F10V1 F10V2 in %")
    report("constant rho", parts, True)
    report("demean first", slices(grid, mode="centered"))
    report("fixed mask", slices(grid, mode="fixed"))
    report("deep -0.8", slices(grid, [-.8]+[-.5]*6))
    report("deep -0.5", slices(grid, [-.5]+[-.8]*6))
    test = slices(grid, -.8)
    print("Africa S10 fixed -0.8: mean at 541 km and roots",
          summary(integrate(test, 541))[1][0, 0], *roots(test, 0, np.eye(7)[4]))
    for off in (-10, 10):
        report(f"sector {off}", slices(grid, offset=off))
    for n in (2, 4, 8):
        report(f"bilinear {2/n:g}", slices(refinement(grid, n)))


def output(parts, writer=None):
    print("h, sector, mass share of full shell, T(%), B, U, d/db, S10 F10V1 F10V2 (%)")
    for lo, hi, _ in parts:
        for uniform in (False, True):
            check(abs(quad(lo, hi, uniform)/float(mass(lo, hi, uniform))-1) < 1e-12,
                  "radial quadrature")
    for h in WINDOWS:
        m = integrate(parts, h)
        terms, values = summary(m)
        for r, name in enumerate(LABELS):
            t, b, u = terms[r]
            row = [m[r, 0]/float(mass(0, h)), t, b, u, b-u, *values[r]]
            print(f"{h:7.3f} {name:7}", *(f"{x:+.7f}" for x in row))
    for r, name in enumerate(LABELS):
        for label, w in zip(("d/db", *NAMES), ([0, 0, 1, -1, 0, 0, 0], *np.eye(7)[-3:])):
            found = roots(parts, r, w)
            print("roots (km)", name, label, *(f"{h:.6f}" for h in found or []))
    if writer:
        writer.writerow(("h0_km", "h1_km", "sector", "area_over_globe",
                         "thermal_pct", "B", "U", *(s+"_pct" for s in NAMES)))
        for lo, hi, q in parts:
            terms, values = summary(q)
            for r, name in enumerate(LABELS):
                writer.writerow((lo, hi, name, *(f"{x:.12f}" for x in
                                                (q[r, 0], *terms[r], *values[r]))))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("tx", type=Path, help="TX2011_percent.r0.0-n4c.nc")
    ap.add_argument("--layers", type=Path, help="write per-interval means to a new CSV")
    ap.add_argument("--supplement", type=Path, help="also check TX input against S3 with pdftotext")
    args = ap.parse_args()
    if args.supplement:
        from papers import SUPP, parse_table, text
        table = parse_table(text(verified(args.supplement, SUPP), 9), "S3")
        for name, b, u in zip(NAMES, BASE, TOP):
            check(tuple(map(float, table["TX2011", name][-4:])) == (RU, RB, u, b), "S3 TX inputs")
    grid = load(args.tx)
    parts = slices(grid)
    if args.layers:
        with args.layers.open("x", encoding="ascii", newline="") as f:
            output(parts, csv.writer(f, lineterminator="\n"))
    else:
        output(parts)
    bounds(grid, parts)
    show_examples(grid, parts)
    meaning_of_c(grid, parts)


if __name__ == "__main__":
    main()
