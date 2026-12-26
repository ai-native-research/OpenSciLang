"""Direct checks with explicit parameters and no prefix optimization.
Only a numerical comparison. See joint_signs.py for enclosures.
By dainuofei, CC BY 4.0.
"""

import argparse
import math
from fractions import Fraction as F
from pathlib import Path

from layers import check, quad
from windows import load


def compute(grid, pacific, offset, ampl, cuts, h):
    # Use two moving jumps at their adverse endpoints. Higher jumps do not
    # contribute below 540 km. Area differences use the sine product formula.
    j = int(pacific)
    heights = [0, 191, 240 + j, 390 + j, h]
    p, q = (1.0, 0.0) if pacific else (0.8, 0.2)
    terms, weights, counts = [], [], []
    for k, (lo, hi) in enumerate(zip(heights, heights[1:])):
        r, c = (0.4, q) if k else (0.1, p)
        a = ampl[bool(k)]
        t = F(str(cuts[k]))
        check(F(".5") <= t <= F(".8") and F(".9") <= a <= F("1.1"), "test range")
        speeds, areas, selected = [], [], []
        for lat, row in zip(grid.lat, grid.v[max(0, k - 1)]):
            y = int(lat)
            l, u = (y - 1 if y != -88 else -90), (y + 1 if y != 88 else 90)
            weight = math.cos(math.radians((u + l) / 2)) * math.sin(math.radians((u - l) / 2)) / 180
            for lon, v in zip(grid.lon, row):
                slow = a * F(float(v)) < -t
                x = ((int(lon) + 80 - offset) % 360) < 180
                if slow and x != pacific:
                    selected.append(len(areas))
                speeds.append(r * float(a) * float(v) + c * slow)
                areas.append(weight)
        mean = math.fsum(x * y for x, y in zip(speeds, areas))
        counts.append(len(selected))
        width = quad(lo, hi)
        weights.append(width * math.fsum(areas[i] for i in selected))
        terms.append(width * math.fsum(areas[i] * (speeds[i] - mean) for i in selected))
    value = math.fsum(terms) / math.fsum(weights)
    print(
        f"{'PA' if pacific else 'AF'} shift={offset:+d} H={h:.12f} "
        f"counts={counts} mean={value:+.12g} %"
    )
    return counts, value


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("tx", type=Path)
    g = load(ap.parse_args().tx)
    d = F(499055, 16278161)
    x = F(8388608, 8651171) + F(1, 10**8)
    y = F(33554432, 32749335) - F(1, 10**8)
    check(1 - d <= x <= 1 + d and 1 - d <= y <= 1 + d, "basal amplitude")
    af, va = compute(g, False, 0, (x, 1 - d), [0.5, 0.8, 0.8, 0.8], 486.19)
    pa, vp = compute(g, True, 0, (y, 1 + d), [0.8, 0.5, 0.5, 0.5], 486.19)
    pb, vq = compute(g, True, 0, (y, 1 + d + F(1, 10**10)), [0.8, 0.5, 0.5, 0.5], 486.19)
    check(pb == [*pa[:3], pa[3] + 1], "one more Pacific cell")
    check(min(va, vp, -vq) > 1e-7, "event signs")
    for amplitude, sign in [("0.02401964890", -1), ("0.02401964892", 1)]:
        a, b = 1 - F(amplitude), 1 + F(amplitude)
        h = 482.588619093
        _, va = compute(g, False, -8, (a, a), [0.502, 0.8, 0.8, 0.8], h)
        _, vp = compute(g, True, -10, (b, b), [0.8, 0.5015, 0.5002, 0.5002], h)
        check(min(va * sign, -vp * sign) > 1e-13, "shifted profiles")
