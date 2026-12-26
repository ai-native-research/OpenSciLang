"""Deterministic decimal tables. dainuofei, CC BY 4.0."""

import csv
from fractions import Fraction as F

from band import CROSS, B, G, M, X, bracket, u_of
from levels import GS
from measure import BOND_PAIRS
from sectors import N, bonds
from witness import down, rounded, up


def save(folder, name, header, rows):
    with (folder / name).open("w", newline="", encoding="utf-8") as fp:
        writer = csv.writer(fp, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def grid(est, folder):
    cells = [
        (
            down(c.left_end, 3),
            up(c.right_end, 3),
            " ".join(c.active),
            down(c.thresholds[0], 4),
            up(c.thresholds[1], 4),
            c.tests,
        )
        for c in est.cells
    ]
    save(folder, "barriers.csv", "u_left u_right active_blocks t_left t_right tests", cells)
    rows = []
    for g in sorted({F(i, 20) for i in range(41)} | {F(".48"), F(".52")}):
        u = u_of(g)
        x0, x1, _, _ = bracket(CROSS[1][4])
        assert g < x0 or g > x1
        triplet = M if g < x0 else X
        p, s, t = [est.at(key, u) for key in (G, B, triplet)]

        # One rounding check per cell. No decimal re-use for E/N or gaps.
        def show(lo, hi):
            return rounded((lo + hi) / 2, 30, (hi - lo) / 2)

        k = 1 + g
        singlet = (s.low - p.high, s.high - p.low)
        trip = (t.low - p.high, t.high - p.low)
        assert singlet[1] < trip[0] or trip[1] < singlet[0]
        gap = min(singlet, trip)
        lo, hi = k * p.low, k * p.high
        assert F(up(hi, 36)) - F(down(lo, 36)) == F(1, 10**36)
        assert F(up(hi / 16, 36)) - F(down(lo / 16, 36)) == F(1, 10**36)
        rows.append(
            (
                rounded(g, 2),
                show(lo, hi),
                show(lo / 16, hi / 16),
                down(lo, 36),
                up(hi, 36),
                down(lo / 16, 36),
                up(hi / 16, 36),
                show(k * s.low, k * s.high),
                show(k * t.low, k * t.high),
                show(k * singlet[0], k * singlet[1]),
                show(k * trip[0], k * trip[1]),
                "M" if triplet == M else "X",
                show(*gap),
            )
        )
    save(
        folder,
        "grid.csv",
        "g E0 E0_per_site E0_lo E0_hi per_site_lo per_site_hi Es Et gap_s gap_t k_t gap_normalized",
        rows,
    )


def irrep(x, y, z):
    if x != y:
        return "E"
    return {"++": "A1", "--": "A2", "+-": "B1", "-+": "B2"}[x + z]


def labels(level, periodic):
    x, y, z, f = level.key.split("/")
    assert f == ("-" if level.spin % 2 else "+")
    if not periodic:
        return "-", irrep(x, y, z)
    i, j = int(x[0]), int(y[0])
    star = sorted(
        {(sx * a % 4, sy * b % 4) for a, b in [(i, j), (j, i)] for sx in (-1, 1) for sy in (-1, 1)}
    )
    assert level.mult % len(star) == 0
    tag = irrep(x[1], y[1], z) if i == j and i != 1 else "-"
    return " ".join(f"({a},{b})" for a, b in star), tag


def bc(periodic):
    return "P" if periodic else "O"


def low_rows(spectra):
    rows = []
    for (p, g), groups in spectra.items():
        base = groups[0][0]
        for i, group in enumerate(groups, 1):
            for x in group:
                k, ir = labels(x, p)
                energy = rounded(x.rho, 16, x.err)
                gap = rounded(x.rho - base.rho, 16, x.err + base.err)
                rows.append(
                    (
                        bc(p),
                        rounded(g, 2),
                        i,
                        energy,
                        gap,
                        x.spin,
                        k,
                        ir,
                        x.key,
                        x.mult,
                        (2 * x.spin + 1) * x.mult,
                    )
                )
    return rows


def summary(spectra, obs):
    rows = []
    for (p, g), data in obs.items():
        base = data.base
        levels = spectra[p, g]
        sn = next(x for row in levels[1:] for x in row if x.spin == 0)
        tr = next(x for row in levels[1:] for x in row if x.spin == 1)
        eta = base.eta
        low = [rounded(x.rho - base.rho, 16, base.err + x.err) for x in (sn, tr)]
        S = [rounded(data.S[q], 16, 15 * eta) for q in [(2, 2), (2, 0), (0, 2)]]
        samples = [
            ((5, 6), (1, 2)),
            ((5, 6), (9, 10)),
            ((5, 6), (13, 14)),
            ((5, 9), (4, 8)),
            ((5, 9), (6, 10)),
            ((5, 9), (7, 11)),
            ((4, 5), (6, 7)),
            ((1, 5), (9, 13)),
            ((5, 6), (0, 4)),
        ]
        D = [rounded(data.D[tuple(sorted(pair))], 16, F(3, 2) * eta) for pair in samples]
        C = [rounded(data.C[b], 16, eta) for b in [(0, 1), (1, 2), (2, 3), (4, 5), (5, 6), (6, 7)]]
        rows.append(
            (
                bc(p),
                rounded(g, 2),
                rounded(base.rho, 16, base.err),
                rounded(base.rho / N, 16, base.err / N),
                *low,
                *S,
                rounded(data.S[2, 2] / N, 16, 15 * eta / N),
                rounded(data.mean, 16, eta),
                rounded(data.variance, 16, F(3, 2) * eta),
                *C,
                *D,
            )
        )
    return rows


def boundary(obs):
    pn, pj = bonds(True)
    on, oj = bonds(False)
    dn, dj = set(pn) - set(on), set(pj) - set(oj)
    assert (len(dn), len(dj)) == (8, 14)
    for g in GS:
        p, o = obs[True, g], obs[False, g]

        def seam(data, g=g):
            return sum(data.C[b] for b in dn) + g * sum(data.C[b] for b in dj)

        delta = p.base.rho - o.base.rho
        err = p.base.err + o.base.err
        ep = (8 + 14 * g) * p.base.eta
        eo = (8 + 14 * g) * o.base.eta
        assert delta - seam(p) > err + ep and seam(o) - delta > err + eo
        yield (
            rounded(g, 2),
            rounded(delta, 16, err),
            rounded(seam(p), 16, ep),
            rounded(delta - seam(p), 16, err + ep),
            rounded(seam(o), 16, eo),
            rounded(seam(o) - delta, 16, err + eo),
        )


def observables(spectra, obs, folder):
    save(
        folder,
        "levels.csv",
        "bc g rank E gap S k_in_pi_over_2 D4 block n_M0 n_full",
        low_rows(spectra),
    )
    save(
        folder,
        "summary.csv",
        "bc g E0 E0_per_site gap_s gap_t Spp Sp0 S0p m2 Dx var_Dx "
        "C01 C12 C23 C45 C56 C67 D56_12 D56_9-10 D56_13-14 D59_48 D59_6-10 "
        "D59_7-11 D45_67 D15_9-13 D56_04",
        summary(spectra, obs),
    )
    save(folder, "boundary.csv", "g E_P_minus_E_O W_P internal_cost W_O energy_gain", boundary(obs))
    names = [bc(p) + rounded(g, 2) for p, g in obs]
    points = list(obs.values())
    crows = (
        (i, j, *(rounded(x.C[i, j], 16, x.base.eta) for x in points))
        for i in range(N)
        for j in range(i, N)
    )
    save(folder, "pairs.csv", "i j " + " ".join(names), crows)
    srows = (
        (a, b, *(rounded(x.S[a, b], 16, 15 * x.base.eta) for x in points))
        for a in range(4)
        for b in range(4)
    )
    save(folder, "structure.csv", "nx ny " + " ".join(names), srows)

    def drows():
        for b, e in BOND_PAIRS:
            row = [*b, *e]
            for x in points:
                eta = x.base.eta
                row.append(rounded(x.raw(b, e), 16, F(9, 8) * eta))
                row.append(rounded(x.D[b, e], 16, F(3, 2) * eta))
            yield row

    header = "i j k l " + " ".join(f"{s}_raw {s}_D" for s in names)
    save(folder, "dimers.csv", header, drows())


def curves(est, folder):
    """Certify interpolation in u, including the triplet cusp.

    All three minima (G, B and the minimum in odd spin parity) are concave.
    Their lower chords and fixed affine upper trials apply on arbitrary cells.
    """

    def points(u):
        active = {
            k
            for cell in est.cells
            if cell.left_end <= u <= cell.right_end
            for k in cell.active
            if k in (M, X)
        }
        odd = min([est.at(k, u) for k in sorted(active)], key=lambda p: p.high)
        assert odd.low <= min(est.at(k, u).low for k in active)
        return (est.at(G, u), est.at(B, u), odd)

    limit = F(199, 10**6)
    queue = [(F(0), F(1))]
    knots = set()
    errors = []
    while queue:
        a, b = queue.pop()
        mid = (a + b) / 2
        center = points(mid)
        err = max(
            p.w.ray(1 - u, u, cost) - q.low
            for u in (a, b)
            for p, q, cost in zip(center, points(u), (F(1, 2), F(1, 2), F(0)))
        )
        if err <= limit:
            assert 0 <= err
            knots.update((a, b))
            errors.append(err)
        else:
            assert b - a > F(1, 2**22)
            queue.extend([(a, mid), (mid, b)])
    rows = []
    for u in sorted(knots):
        a, b, t = points(u)
        x = rounded(u, 22)
        assert F(x) == u
        gaps = []
        for p in (b, t):
            gap = rounded(p.low - a.low, 14)
            true_lo, true_hi = p.low - a.high, p.high - a.low
            assert abs(F(gap) - true_lo) < F(1, 10**13)
            assert abs(F(gap) - true_hi) < F(1, 10**13)
            gaps.append(gap)
        rows.append((x, *gaps))
    assert len(rows) == len(errors) + 1
    print(
        "linear interpolation in u, pieces",
        len(errors),
        "absolute error <=",
        up(max(errors) + F(1, 10**13), 10),
    )
    save(folder, "curves.csv", "u normalized_singlet_gap normalized_triplet_gap", rows)
