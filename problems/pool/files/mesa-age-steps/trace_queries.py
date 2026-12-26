"""Diagnostic with *deliberately invalid* interpolation input. See CHOICES.md.
No code or source from NumPy is distributed. Uses the public np.interp API.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
from pathlib import Path

import numpy as np
from choices import COARSE, FINE, read

REVISION = "afcbc6d21a88a7b59c5bfe115198e24ed51b3dae"


def demo(table):
    rows, groups = read(table)
    ids = groups["1.5"]

    def arrays(indices):
        a, b = np.asarray([rows[i] for i in indices], dtype=np.float64).T
        return np.ascontiguousarray(a), b / 10**6

    xp, beta = arrays(ids)
    clean = arrays([i for i in ids if i != 625])
    assert np.all(np.diff(clean[0]) > 0)
    assert len(ids) == 797 and ids[0] == 570 and ids[-1] == 1366
    x = {i: float(rows[i][0]) for i in ids}
    print("NumPy", np.__version__, np.version.git_revision)
    print("Deliberate violation: one decreasing age step")
    for label, (ages, values) in [("raw", (xp, beta)), ("omit 625", clean)]:
        alone = np.interp(x[628], ages, values)
        pair = np.interp([x[624], x[628]], ages, values)
        print(label, "628 alone, 624 then 628", f"{alone:.12f}", f"{pair[1]:.12f}")
    if np.version.git_revision != REVISION:
        print("Other source revision. The checks below depend on a specific search path.")
        return

    coarse, fine = arrays(COARSE), arrays(FINE)
    # Any possible preceding input can only change the selected edge.
    # Probe each row and each midpoint, including queries outside the range.
    unique = np.unique(xp)
    left, right = unique[:-1], unique[1:]
    previous = np.r_[unique[0] - 1, unique, (left + right) / 2, unique[-1] + 1]
    probes = np.r_[left, (left + right) / 2, np.nextafter(right, left), unique[-1]]
    in_band = (probes >= x[626]) & (probes < x[630])
    assert len(unique) == 796 and in_band.sum() == 12
    one_segment = np.interp(probes[in_band], *coarse)
    five_segments = np.interp(probes[in_band], *fine)
    width = np.abs(one_segment - five_segments)
    assert np.max(width) < 0.005858195
    print(
        "probe count, overlapping-bracket probes, preceding inputs",
        len(probes),
        in_band.sum(),
        len(previous),
    )

    def close(a, b):
        return np.max(np.abs(a - b)) < 2e-15

    # Include queries just below each right endpoint. One call also tests
    # the implementation branch that can compute slopes in advance.
    raw_sorted = np.interp(np.sort(probes), xp, beta)
    sorted_band = np.sort(probes[in_band])
    mask = (np.sort(probes) >= x[626]) & (np.sort(probes) < x[630])
    assert close(raw_sorted[mask], np.interp(sorted_band, *coarse))
    # Outside, check ascending and descending arrays, plus every scalar query.
    # Removing 625 replaces the edge on [624,626) as well. Use the unique
    # adjacent bracket in the raw data for that interval.
    reference = np.interp(probes, *clean)
    first = (probes >= x[624]) & (probes < x[626])
    reference[first] = np.interp(probes[first], *coarse)
    for seq in (np.arange(len(probes)), np.arange(len(probes))[::-1]):
        idx = seq[~in_band[seq]]
        assert close(np.interp(probes[idx], xp, beta), reference[idx])
        assert close(np.interp(probes[seq], *clean), np.interp(probes, *clean)[seq])
    single = np.array([np.interp(t, xp, beta) for t in probes])
    assert close(single[~in_band], reference[~in_band])
    assert close(single[in_band], five_segments)

    errors = []
    for t, one, many in zip(probes[in_band], one_segment, five_segments):
        assert close(np.interp([x[624], t], xp, beta)[-1], one)
        vals = np.array([np.interp([u, t], xp, beta)[1] for u in previous])
        errors.append(np.minimum(abs(vals - one), abs(vals - many)).max())
        assert np.min(abs(vals - one)) < 2e-15 and np.min(abs(vals - many)) < 2e-15
    assert max(errors) < 2e-15
    print("two-query comparisons", len(errors) * len(previous), "max error < 2e-15")
    print("all branch tests passed for this implementation, this track")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path)
    demo(parser.parse_args().table)
