"""How much can the RV difference change? Conditional global bounds, not probabilities.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import argparse
import math
from collections import Counter
from pathlib import Path

import obtain as o
from catalogue import load, update
from model import (
    ZERO,
    A,
    State,
    Updated,
    cartesian,
    light,
    limits,
    m,
    need,
    search,
    sq,
    stars,
)
from run import NO, components, coordinates, write


def geometry(a):
    top = budget = A(0)
    for t in (a.l, a.r):
        low = t.p - 5 * t.e
        top += light(t.mag(low, 5))
        budget += m.K * (m.norm(*t.local[0]) + 5 * m.norm(t.ea, t.eb)) / low
    return a.sh * budget / a.ch, limits(a), 22 * m.V0 * top / 10


def category(T, maximum, c, h):
    # The intermediate case would need more work. Never call it "forced".
    t = abs(c) - h
    if t > maximum:
        return "out"
    if -t > T:
        return "cover" if -t > maximum else "cancel"
    if t > T and t < maximum:
        return "forced"
    return "intermediate"


def unconstrained_depth(a, row, upper):
    """Exhibit r beyond the new cap, at zero arithmetic mean and free difference.
    Depth targets were chosen after inspecting preliminary bounds.
    """
    for d in (20, 10, 6, 4, 3, 2, 1, -500, -400, -310):
        x = A(0)
        y = A(float(d * a.p0 / (a.yfac - a.pm * d)))
        p, q, _, v = search.velocity(a, x, y)
        cost = sq(y - a.d0)
        if not cost < 25:
            continue
        direct = (x, y, *ZERO[2:])
        _, t = search.Decision(a, 5, 11, cap=0).guess(x, y, 25 - cost, p, q, v)
        for trial in (direct, t):
            if trial is None:
                continue
            budget, depth, factor = a.witness(trial, 0)
            if budget <= 25 and factor < A(11) / 10:
                total, _, native = cartesian.native(row, a, trial)
                scale, D, r, avg, _ = cartesian.check(native, 0)
                need(total <= 25 and scale < A(11) / 10 and avg == 0, "zero mean")
                need(abs(scale - factor) < A("1e-18") and abs(depth - D) < A("1e-18"), "far check")
                if r > upper:
                    return dict(
                        old_r_au=r, old_cost=total, old_D=D, old_mass_factor=scale, **coordinates(trial)
                    )
    raise ValueError(("no far witness", row["row1"]))


def forced_case(era, a, row, obs, geom):
    T, maximum, massfactor = geom
    (v1, e1), (v2, e2) = obs
    c, h = v2 - v1, 3 * (e1 + e2) + 1
    forced = a.ch * (abs(c) - h - T)
    need(forced > 0, "nonzero velocity component")
    top = massfactor / sq(forced)
    upper = math.ceil(float(top))
    need(upper - 1 < top < upper, "integer upper bound")
    control = unconstrained_depth(a, row, upper)
    # Z is equal parallax, NOT zero residual from the measured parallax.
    st = State(a, ZERO)
    X, Y, Z = st.xyz
    need(st.fits(a, stars(obs)), "two velocities jointly")
    # Additionally hold the V=50 baseline fixed and add only the difference.
    px = (abs(X) - 100 * a.sh).max(A(0))
    pz = (abs(Z + a.ch * c) - a.ch * h).max(A(0))
    need(sq(px) + sq(Y) + sq(pz) < st.limit, "cap50 + difference")

    # With arbitrary common offset, vary rho in a projected joint ellipse.
    def threshold(width):
        need(width > 1, "invert ellipse")
        return (sq(e1) + sq(e2) - sq((width - 1) / 3)) / (2 * e1 * e2)

    required = (abs(Z + a.ch * c) - (st.limit - sq(Y)).sqrt()) / a.ch
    ok = threshold(required)
    no = threshold(abs(c) - maximum)
    lo, hi = math.floor(float(ok) * 100000), math.ceil(float(no) * 100000)
    need(-100000 < lo and A(lo) / 100000 < ok < no < A(hi) / 100000 and hi < 0, "rho bracket")
    p, q, _, _ = a.parameters(A(0), A(0))
    near = m.D0 * a.sh * (1 / p + 1 / q)
    return dict(
        era=era,
        row1=row["row1"],
        min_abs_delta=abs(c) - h,
        max_correction=T,
        bisector_floor=forced,
        near_au=near,
        upper_au=upper,
        rho_ok=lo / 100000,
        rho_no=hi / 100000,
        **control,
    )


def collect(data, out, bits):
    m.constants(bits)
    obs, _, _, _, basic = load(data)
    files = {"EDR3": "decisions", "AGIS": "agis_rv"}
    labels = {k: o.unique(o.read(out / (n + ".csv")), "row1") for k, n in files.items()}
    controls = [(0, 0), (1, 0), (3, 0), (3, 0.5), (3, 1), (5, 0), (5, 0.5), (5, 5)]
    counts = {(era, k, b): Counter() for era in files for k, b in controls}
    result, separation = [], []
    for r, old in m.data():
        j = r["row1"]
        z = tuple(obs[r["source_id" + i]].main for i in "12")
        if None in z:
            continue
        c, e = components(z)
        info = {"row1": j}
        for era in files:
            u = labels[era][j]
            row = r if era == "EDR3" else update(r, basic)
            a = m.Pair(r, old) if era == "EDR3" else Updated(row)
            T, maximum, gm = geometry(a)
            for k, b in controls:
                what = category(T, maximum, c, k * e + 2 * b)
                counts[(era, k, b)][what] += 1
            what = category(T, maximum, c, 3 * e + 1)
            need(what != "intermediate", "check ambiguous interval")
            if what == "forced":
                separation.append(forced_case(era, a, row, z, (T, maximum, gm)))
            # Holding the old cap, difference alone changes the answer only
            # outside the global range. For cancel/cover this follows identically.
            cap = u["cap50"] == "1" or what == "out"
            need(cap == (u["main"] in NO), "unexpected difference on observed pairs")
            need((u["delta"] in NO) == (u["free"] == "1" or what == "out"), "difference")
            info[era] = what
            info[era + "_cap50_delta"] = int(cap)
        result.append(info)
    tables = []
    for (era, k, b), n in counts.items():
        need(sum(n.values()) == len(result), "denominator")
        tables.append(
            {
                "era": era,
                "k": k,
                "b": b,
                "cover": n["cover"],
                "cancel_only": n["cancel"],
                "intermediate": n["intermediate"],
                "forced": n["forced"],
                "out": n["out"],
            }
        )
    write(out, "information", result)
    write(out, "widths", tables)
    write(out, "seven", separation)
    print(len(result), "pairs with two RVs", len(separation), "separation bounds across both eras")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("data", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--bits", type=int, default=192)
    args = cli.parse_args()
    collect(args.data, args.out, args.bits)
