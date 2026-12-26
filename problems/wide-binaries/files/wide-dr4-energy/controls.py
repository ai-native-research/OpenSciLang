"""Deterministic controls on artificial stars, no archive access.
See README.md. CC BY 4.0. dainuofei with OpenAI Codex (GPT-6).
"""

from itertools import product

import independent as iv
from cases import Case
from energy import A, Joint, columns, m, need, search


# Separation 4 arcsec, across longitude zero. At parallax 10 mas, 1 au/yr
# tangential velocity corresponds to 10 mas/yr. Both absolute G values are 8.
def sample():
    one = {
        "ra": -2 / 3600,
        "dec": 0,
        "parallax": 10,
        "pmra": 0,
        "pmdec": 0,
        "parallax_error": 1 / 2**16,
        "pmra_error": 1 / 2**16,
        "pmdec_error": 1 / 2**16,
        "parallax_pmra_corr": 0.25,
        "parallax_pmdec_corr": -0.125,
        "pmra_pmdec_corr": 0.5,
        "phot_g_mean_mag": 13,
        "phot_g_mean_flux_over_error": 1000,
    }
    return [one, one | {"ra": 2 / 3600}]


def join(stars):
    return {"row1": "0", "bin_au": "250-500"} | {
        k + t: x for t, r in zip("12", stars, strict=True) for k, x in r.items()
    }


def build(stars):
    first = Joint(join(stars), 5, A(1))
    other = tuple(
        iv.Source(j, (stars, stars), iv.Sky(s), Case("input", 0), None)
        for j, s in enumerate(stars)
    )
    return first, other


def close(x, y):
    need(abs(x - y) < A("1e-35"), "reference value")


def rejected(fn):
    try:
        fn()
    except (ArithmeticError, ValueError):
        return
    raise RuntimeError("invalid control was accepted")


def run():
    m.constants(224)
    s = sample()
    h = A(float(s[1]["ra"])) * A.pi() / 180
    au = 2 * h.sin() * m.D0 / 10
    mass = (
        A(10).log()
        * (A(31290000) - 15406000 * 8 + 2751300 * 64 - 216610 * 512 + 5991 * 4096)
        / 10000000
    ).exp()
    L = m.K * m.K * au / (4 * m.V0 * mass)
    need(399 < au < 401 and L > 2, "units")
    for axis, cap, reverse in product(
        ("zero", "pmra", "pmdec"), (0, 50, None), (False, True)
    ):
        obs = sample()
        if axis != "zero":
            obs[1][axis] = 10
        if reverse:
            obs = obs[::-1]
        primary, other = build(obs)
        ratio = primary.witness(search.ZERO, cap)[2]
        result = iv.positive(other, iv.ZERO, cap)
        if axis == "zero":
            exact = A(0)
        elif axis == "pmdec":
            exact = L
        else:
            exact = (
                A(0) if cap is None else L * (h.cos() - 2 * h.sin() * cap / m.K) ** 2
            )
        close(ratio, exact)
        close(result[2], exact)
        close(result[3], au)
        w = search.Decision(primary, 5, 11, cap).run()
        case = Case("orbit", 0, V=cap)
        if exact > 2:
            need(w is None, "high-speed exclusion")
            iv.exclusion(other, case)
            rejected(
                lambda result=result, case=case: iv.ensure_point(result, case, iv.ZERO)
            )
        else:
            need(exact < A("1e-30") and w == search.ZERO, "co-motion")
            iv.ensure_point(result, case, iv.ZERO)

    # d0 exactly 5. Equal distance uses the *entire* closed budget.
    # With a smaller budget it is ruled out, while unequal distance works.
    a, b = sample()
    a["parallax_error"] = 3 / 512
    b["parallax_error"] = 4 / 512
    a["parallax"] += 25 / 512
    for star in (a, b):
        star["parallax_pmra_corr"] = star["parallax_pmdec_corr"] = 0
    pair, other = build([a, b])
    need(pair.d0 == 5, "gap equality")
    need(search.Decision(pair, 5, 11, 50, 0).accepts(search.ZERO), "closed radius")
    need(search.Decision(pair, 3, 11, 50, 0).run() is None, "smaller radius")
    iv.exclusion(other, Case("plane", 0, R=3, D=0))
    pt = (A(0), A(5), *(A(0),) * 6)
    need(search.Decision(pair, 3, 11, 50).accepts(pt), "nonzero depth")
    iv.ensure_point(iv.positive(other, pt, 50), Case("deep", 0, R=3), pt)

    # The two mixed means must preserve the signed parallax contrast exactly.
    old = sample()
    new = [old[0] | {"parallax": 11}, old[1] | {"parallax": 13}]
    for code, expected in ((53, (12, 12)), (55, (9, 11))):
        x = columns(join(old), new, Case("mean", code, mode="mean"))
        need((x["parallax1"], x["parallax2"]) == expected, "common-distance component")
    rejected(lambda: build([a | {"pmra_pmdec_corr": 2}, b]))
    rejected(lambda: build([a | {"phot_g_mean_mag": 10}, b]))
    print(
        "Passed: 18 analytic geometries, closed budget, depth, mixed means, invalid inputs."
    )


if __name__ == "__main__":
    run()
