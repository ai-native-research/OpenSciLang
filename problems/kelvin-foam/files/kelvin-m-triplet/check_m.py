"""Verify the M-point comparisons. Run from the OpenSciLang root.
No network, upstream imports, or local writes. Use -B without -O.
"""

import argparse
import json
import sys
from contextlib import redirect_stdout
from hashlib import sha256

import algebra
from inputs import HERE, Q, configure, trials

NANO = 10**9


def enclose(q):
    """An outward interval in integer units of 1e-9."""
    assert isinstance(q, Q)
    return [(q * NANO) // 1, -((-q * NANO) // 1)]


def digest(matrix):
    h = sha256()
    for (i, j), value in sorted(matrix.items()):
        assert type(value) is int
        h.update(f"{i} {j} {value}\n".encode("ascii"))
    return h.hexdigest()


def one_matrix(space, loc, alternate=False):
    import cr

    mat, n, r = cr.assemble(space, loc)
    if alternate:
        # Reverse the labels before breaking minimum-degree ties.
        perm = algebra.min_degree({(n - 1 - j, n - 1 - i): a for (i, j), a in mat.items()}, n)
        order = [n - 1 - i for i in perm]
    else:
        order = algebra.min_degree(mat, n)
    if loc.boost and not alternate:
        # Keep y last so the sign of its final pivot is visible.
        order = [i for i in order if i != n - 1] + [n - 1]
    _, neg, small, _work = algebra.reduce(mat, order, n)
    assert neg >= r and small > 0
    return {
        "order": n,
        "auxiliary": r,
        "negative_pivots": neg,
        "net": neg - r,
        "min_abs_pivot_integer": small,
        "matrix_sha256": digest(mat),
    }


def count_all(label, cut, loc, expected, cert, alt):
    from geometry import fmt
    from topology import SECTORS, M, sector

    rows = {}
    for s in SECTORS:
        rows[s] = one_matrix(sector(M, s), loc, alt)
    net = [rows[s]["net"] for s in SECTORS]
    print(
        label, "finite", fmt(loc.lam), "penalty", loc.pen, "lower threshold", fmt(cut), "net", net
    )
    assert net == expected
    cert[label] = {"continuous_nano": enclose(cut), "inertia": rows}


def compare(label, s, parity, level, pen, params, T, est, mom, cost, metrics, cert, alt):
    from comparison import calibrated
    from geometry import fmt
    from topology import M, sector

    lam = Q(level)
    ws = sector(M, s, parity)
    assert ws[2] == (2 if pen else 0)
    print(
        label,
        "sector",
        s,
        "swap",
        parity,
        "finite",
        level,
        "P",
        pen,
        "sigma_G, sigma_M, h, delta_b",
        *params,
    )
    loc, cut = calibrated(mom, cost, metrics, est, lam, ws, T, *map(Q, params), pen=pen)
    row = one_matrix(ws, loc, alt)
    print(
        "order, aux, negative, net, continuous",
        *(row[k] for k in ("order", "auxiliary", "negative_pivots", "net")),
        fmt(cut),
    )
    assert row["net"] == 0
    cert[label] = {
        "continuous_nano": enclose(cut),
        "C_nano": enclose(loc.C),
        "H_nano": enclose(loc.Hq),
        "inertia": row,
    }
    return cut


def verify(level, table_path=None, finer=False, alternate=False):
    import budgets
    import comparison
    import coons
    import cr
    import geometry
    import trial
    from topology import (
        FOURTH,
        GUARD,
        LEAD,
        PAIR,
        M,
        check_group,
        check_maps,
        read_field,
        sector,
    )

    algebra.test()
    check_group()
    check_maps()
    mom, cost = geometry.verify()
    table = trials(table_path)
    cert = {"scale_bits": algebra.UNIT.bit_length() - 1}
    b = cr.base(mom, cost, Q(".19"))
    print("Two moments: min a, k, G, D, B^2", geometry.fmt(b.amin, b.k, b.G, b.D, b.B2))
    lam = Q("2.35")
    cut = cr.transfer(b, lam, 6)
    assert cut > Q("2.34")
    count_all("count234", cut, cr.coarse(b, lam, 6), [1] * 8, cert, alternate)
    coarse_caps = {LEAD: "2.159", PAIR: "2.217", FOURTH: "2.336"}
    stats = {}
    for s, cap in coarse_caps.items():
        T, _ = read_field(table, s)
        est = trial.basic(T, mom)
        assert est.coarse < Q(cap)
        cert["coarse " + s] = enclose(est.coarse)
        # Keep the checked expansion; both the coarse and refined tests use it.
        stats[s] = (T, est)
    print("PASS coarse: positive ranks 13 through 24 are at the three M points")
    if level == "coarse":
        return cert

    lam = Q("2.109")
    cut = cr.transfer(b, lam, 6)
    assert cut > Q("2.099")
    count_all("count2099", cut, cr.coarse(b, lam, 6), [0, 1, 1, 1, 0, 0, 0, 1], cert, alternate)
    n, N = (12, 48) if finer else (8, 32)
    print("Coons subdivisions n,N", n, N)
    metrics = coons.allmetrics(n, N)
    cert["subdivisions"] = [n, N]
    settings = {
        LEAD: (1, (".2", "1", "8", ".50"), "1.965", "1.960", "2.090"),
        PAIR: (None, (".14", ".6", "5", ".52"), "2.098", "2.093", "2.1865"),
        FOURTH: (-1, (".2", "1", "8", ".50"), "2.160", "2.155", "2.305"),
    }
    for s, (swap, params, lv, lower, upper) in settings.items():
        T, est = stats[s]
        val = trial.refine(est, metrics)
        assert val < Q(upper)
        cert["upper " + s] = enclose(val)
        if swap:
            # Resolution of the unique low direction within this sector.
            whole = sector(M, s)
            a, both = sector(M, s, swap), sector(M, s, -swap)
            assert a[2] == 0
            assert all(a[k] + both[k] == whole[k] for k in (1, 2, 3))
            assert any(any(T[key]) for key, *_ in a[0])
            print("Restricted CR dimension, independent pressures", a[3], a[2])
        low = compare(
            "lower " + s, s, swap, lv, 0, params, T, est, mom, cost, metrics, cert, alternate
        )
        assert low > Q(lower)
    print("PASS triplet: ranks 13-15 in (1.960,2.090), all later ranks above 2.093")
    if level == "triplet":
        return cert

    # No stronger geometric file. Use the same arcs to bound the planar areas.
    import projected

    caps = projected.planar(N)
    cert["surplus_nano"] = [enclose(z) for z in caps]
    loc, cut = comparison.uniform(mom, cost, metrics, Q("2.31"), 8)
    assert cut > Q("2.295")
    count_all("count2295", cut, loc, [0, 1, 1, 1, 1, 0, 0, 1], cert, alternate)
    strong = {
        LEAD: ("1.978", "1.973", "2.078"),
        PAIR: ("2.105", "2.100", "2.1796"),
        FOURTH: ("2.1855", "2.1808", "2.293"),
    }
    for s, (lv, lower, upper) in strong.items():
        T, est = stats[s]
        val = budgets.refine_budget(est, metrics, caps)
        assert val < Q(upper)
        cert["strong upper " + s] = enclose(val)
        swap, params = settings[s][:2]
        if s == FOURTH:
            params = (".28", "1.7", "11", ".52")
        low = compare(
            "strong lower " + s, s, swap, lv, 0, params, T, est, mom, cost, metrics, cert, alternate
        )
        assert low > Q(lower)
    T, _ = read_field(table, GUARD)
    est = trial.basic(T, mom, center_only=True)
    val = trial.refine(est, metrics)
    assert val is None
    val = budgets.refine_budget(est, metrics, caps)
    assert val is None
    low = compare(
        "strong lower " + GUARD,
        GUARD,
        None,
        "2.31",
        8,
        settings[PAIR][1],
        T,
        est,
        mom,
        cost,
        metrics,
        cert,
        alternate,
    )
    assert low > Q("2.295")
    print("PASS split: M multiplicities 1,2,1; 64-cell multiplicities 3,6,3; rank 25 > 2.295")
    if level == "split":
        return cert

    # Further bounds do not enter the first three clusters.
    import volume
    from topology import FURTHER, OTHER

    lam = Q("3.8")
    cut = cr.transfer(b, lam, 7)
    assert cut > Q("3.786")
    count_all("count3786", cut, cr.coarse(b, lam, 7), [1] * 8, cert, alternate)

    delta, cap = volume.corrected(T, est, metrics, mom)
    cert["correction -++"] = enclose(delta)
    cert["corrected upper -++"] = enclose(cap)

    T, _ = read_field(table, FURTHER)
    est = trial.basic(T, mom)
    trial.refine(est, metrics)
    val = budgets.refine_budget(est, metrics, caps)
    assert val < Q("2.517")
    cert["upper " + FURTHER] = enclose(val)
    cut = compare(
        "lower " + FURTHER,
        FURTHER,
        -1,
        "2.416",
        0,
        (".2", ".85", "6", ".46"),
        T,
        est,
        mom,
        cost,
        metrics,
        cert,
        alternate,
    )
    assert cut > Q("2.410")

    T, _ = read_field(table, OTHER)
    est = trial.basic(T, mom, center_only=True)
    trial.refine(est, metrics)
    budgets.refine_budget(est, metrics, caps)
    cut = compare(
        "lower " + OTHER,
        OTHER,
        None,
        "2.470",
        8,
        settings[PAIR][1],
        T,
        est,
        mom,
        cost,
        metrics,
        cert,
        alternate,
    )
    assert cut > Q("2.454")
    print("PASS full: ranks 25-30 at M; 25-27 below 2.452; 28-30 in (2.410,2.517)")
    return cert


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="Root containing the four pinned Project Kelvin files")
    parser.add_argument("--level", choices=("coarse", "triplet", "split", "full"), default="full")
    parser.add_argument("--finer", action="store_true", help="Use 12,48 rather than 8,32")
    parser.add_argument(
        "--alternate", action="store_true", help="Change the last elimination order"
    )
    parser.add_argument("--fields", help="Check another table of integers against all inequalities")
    parser.add_argument(
        "--emit", action="store_true", help="Write certificate JSON to stdout, log to stderr"
    )
    args = parser.parse_args()
    with redirect_stdout(sys.stderr if args.emit else sys.stdout):
        configure(args.input)
        result = verify(args.level, args.fields, args.finer, args.alternate)
    if args.emit:
        print(json.dumps(result, indent=2, sort_keys=True))
    elif not (args.fields or args.finer or args.alternate):
        expected = json.loads((HERE / "certificate.json").read_bytes())
        assert result.keys() <= expected.keys()
        if args.level == "full":
            assert set(result) == set(expected)
        assert all(expected[k] == v for k, v in result.items())
        print("PASS stored certificate: all requested rows and matrix digests agree")


if __name__ == "__main__":
    main()
