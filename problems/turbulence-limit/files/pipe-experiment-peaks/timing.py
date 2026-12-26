"""Inspect the statistical (not total) error bars in Fiorini, A.5–A.8
and Figs. A.5–6. Original analysis by dainuofei, CC BY 4.0.
"""

from collections import defaultdict

import numpy as np
import pymupdf as pdf
from scipy.stats import chi2, t


def panel(draws, left, top, bottom, low, high, nticks, e0=None):
    # Obtain the two endpoints and the intercept from the vertical bars.
    bars = defaultdict(list)
    ticks = []
    for d in draws:
        a = d['rect']
        if d['type'] != 's' or a.width >= 0.003 or not left - 0.1 < a.x0 < left + 140:
            continue
        if abs(a.y1 - bottom) < 0.01 and 1 < a.height < 2.3:
            ticks.append(a.x0)
        if top - 0.1 < a.y0 < bottom + 0.1 and a.height > 0.005 and 1.13 < sum(d['color']) < 1.15:
            bars[round(a.x0, 3)].append((a.y0, a.y1))
    assert len(ticks) == nticks and len(bars) == 45
    decade = np.arange(nticks) + (e0 if e0 is not None else -nticks)
    slope, orig = np.polyfit(decade, sorted(ticks), 1)
    assert max(abs(slope * decade + orig - np.sort(ticks))) < 0.003
    x = 10 ** ((np.array(sorted(bars)) - orig) / slope)
    z = np.array([sorted(np.ravel(bars[k])) for k in sorted(bars)])
    assert z.shape == (45, 4) and max(abs(z[:, 2] - z[:, 1])) < 0.003
    return x, low + (bottom - z[:, [3, 1, 0]]) * (high - low) / (bottom - top)


def model(U, V, seconds, intervals):
    # Non-integer df used to avoid choosing a particular rounding rule.
    N = seconds * U / (0.45 * intervals)
    frac = (N[:, None] - 1) / chi2.ppf([0.975, 0.025], N[:, None] - 1)
    mean = t.ppf(0.975, N - 1) * np.sqrt(V / N)
    return N, frac, mean


def audit(path, hot):
    with pdf.open(path) as doc:
        draws = doc[137].get_drawings()
        cal3, cal4, press = [doc[i - 1].get_drawings() for i in (136, 137, 140)]
    # PDF p.138, printed p.127. Axes of the two left plots are NOT identical
    # to the axes of the adjacent right plots. T is from each figure caption.
    plots = [
        (
            5,
            hot[0],
            160,
            160,
            (145.96, 142.784, 238.561, 1, 5.5, 3),
            (310.795, 142.585, 238.362, 0.15, 0.55, 4),
        ),
        (
            6,
            hot[-1],
            80,
            100,
            (145.667, 319.424, 415.562, 5, 40, 4),
            (310.207, 319.563, 415.700, 4, 18, 4),
        ),
    ]
    result = []
    for fig, h, T, Ttab, mu, sq in plots:
        x, u = panel(draws, *mu)
        y, v = panel(draws, *sq)
        j = np.argmax(v[:, 1])
        # Pair with Fig. 4.7 by coordinates, shape and dimensional ratio,
        # not solely the rounded Re printed in the caption.
        scale = np.sqrt(v[:, 1] / h['v'])
        reg = max(abs(np.log(y * h['re'] / 0.45 / h['y'])))
        assert j == np.argmax(h['v']) and np.std(scale) < 1.0e-5 and reg < 0.0015
        assert max(abs(np.log(x / y))) < 0.00015
        U, V = u[:, 1], v[:, 1]
        bars = (u[:, 2] - u[:, 0]) / 2
        frac = v[:, [0, 2]] / V[:, None]
        r = {
            'fig': fig,
            're': h['re'],
            'n': len(U),
            'Tcaption': T,
            'Ttable': Ttab,
            'max_dlogy': reg,
            'scale': np.median(scale),
            'scale_sd': np.std(scale),
            'y_peak_m': y[j],
            'U_peak': U[j],
            'V_peak': V[j],
            'mean_bar': bars[j],
            'obs_lo': 1 - frac[j, 0],
            'obs_hi': frac[j, 1] - 1,
            'obs_lo_plus': h['v'][j] * (1 - frac[j, 0]),
            'obs_hi_plus': h['v'][j] * (frac[j, 1] - 1),
        }
        # Independent time proxy (Table 2.2, same probe-3 rows as h).
        Ucl, turns = h['spec']['Ucl'], h['spec']['turns']
        assert Ttab == h['spec']['T']
        r.update(Ucl=Ucl, TUcl_over_R=turns, TfromTurns=turns * 0.45 / Ucl)
        for secs in sorted({T, Ttab}):
            for div in (1, 2):
                N, pred, mean = model(U, V, secs, div)
                a = np.abs(pred - frac)
                b = abs(bars / mean - 1)
                # Worst rounding-only change of the predicted ratios.
                rounding = max(
                    np.max(
                        abs(
                            (fn(N[:, None]) - 1) / chi2.ppf([0.975, 0.025], fn(N[:, None]) - 1)
                            - pred
                        )
                    )
                    for fn in (np.floor, np.ceil)
                )
                r[f'T{secs}_div{div}'] = {
                    'N_at_peak': N[j],
                    'mean_pred': mean[j],
                    'pred_lo': 1 - pred[j, 0],
                    'pred_hi': pred[j, 1] - 1,
                    'pred_lo_plus': h['v'][j] * (1 - pred[j, 0]),
                    'pred_hi_plus': h['v'][j] * (pred[j, 1] - 1),
                    'max_abs_ratio': np.max(a),
                    'mae_ratio': np.mean(a),
                    'max_bar_relative': np.max(b),
                    'mean_bar_relative': np.mean(b),
                    'max_round_change': rounding,
                }
        # The same profile appears with calibration (A.3/4), statistical
        # (A.5/6), friction-velocity (A.8/9) and combined (A.10/14) bars.
        if fig == 5:
            ca = panel(cal4, 311.826, 143.5544, 245.7908, 0.15, 0.50, 5, -4)
            pu = panel(press, 145.1364, 386.1932, 492.0308, 0, 30, 5, 0)
            pv = panel(press, 311.376, 386.5712, 492.410, 2, 11, 5, 0)
        else:
            ca = panel(cal3, 311.5032, 403.4312, 505.8824, 4, 16, 6, -5)
            pu = panel(press, 145.0944, 189.716, 295.2932, 0, 30, 6, 0)
            pv = panel(press, 311.7672, 189.716, 295.2932, 3, 10, 6, 0)
        r['components'] = components(h, j, (y, v), ca, pu, pv)
        result.append(r)
    return result


def components(h, j, stat, cal, press_u, press_v):
    """Recombine *fractional* widths in the order drawn; also try swapping
    the two friction widths. Infer the size of a symmetric change of u_tau
    from mean and variance separately, never presuming a particular sign."""
    (y, v), (yc, c), (xu, p), (xv, w) = stat, cal, press_u, press_v

    def frac(mat):
        return abs(mat[:, [0, 2]] / mat[:, 1:2] - 1)

    # A.3/4 use metres, A.8/9 wall units. A.4 caption alone is ambiguous.
    reg = max(abs(np.log(yc / y)))
    reg2 = max(abs(np.log(np.r_[xu, xv] / np.tile(h['y'], 2))))
    col = max(abs(c[:, 1] / v[:, 1] - 1))
    row = max(abs(w[:, 1] - h['v']))
    assert max(reg, reg2, col, row) < 0.0003, (reg, reg2, col, row)
    u, f = frac(p), frac(w)
    measured = np.c_[h['errlo'], h['errhi']] / h['v'][:, None]
    other = frac(c) ** 2 + frac(v) ** 2
    joined = np.sqrt(other + f**2)
    reverse = np.sqrt(other + f[:, ::-1] ** 2)

    # For power -k and symmetric perturbations ±d of u_tau,
    # the larger magnitude is (1-d)^(-k)-1; smaller is 1-(1+d)^(-k).
    def invert(g, k):
        return np.c_[1 - (1 + g[:, 0]) ** (-1 / k), (1 - g[:, 1]) ** (-1 / k) - 1]

    inv = np.vstack([invert(u, 1), invert(f, 2)])
    mid = np.median(inv)
    pred = np.array([(1 - mid) ** (-2) - 1, 1 - (1 + mid) ** (-2)])
    return {
        'cal_logy': reg,
        'press_logy': reg2,
        'cal_stat_rel': col,
        'press_V_error': row,
        'cal_fraction': frac(c)[j],
        'stat_fraction': frac(v)[j],
        'press_fraction': f[j],
        'total_fraction': measured[j],
        'rss_fraction': joined[j],
        'rss_swap_fraction': reverse[j],
        'max_rss_diff': np.max(abs(joined - measured)),
        'max_rss_own_center': np.max(abs(joined - measured * h['v'][:, None] / h['va'][:, None])),
        'max_swap_diff': np.max(abs(reverse - measured)),
        'mean_medians': np.median(u, axis=0),
        'var_medians': np.median(f, axis=0),
        'd': mid,
        'd_maxdev': np.max(abs(inv - mid)),
        'max_press_discrepancy': np.max(abs(pred - f)),
        'physical_down_up': pred[::-1],
    }


def planning(design, bars):
    """Illustrative integration times for the 18,779 -> 37,558 design.
    Fixed n, Gaussian independent samples *within* each point. Bonferroni
    across the m sites does not assume independence *between* sites.
    Width is evaluated at a posited measured variance; no power claim.
    """
    r = design['hi']
    assert r == 37558 and bars['re'] == r
    U = bars['U_peak']
    out = []
    for m in (2, 36):
        for reserve in (0.0, design['wire_spread']):
            b = (design['budget_pair'] - reserve) / 2
            # At each site require the larger half-width below b.
            alpha = 0.05 / m

            def width(n, value, alpha=alpha):
                k = n - 1
                return value * np.max(abs(k / chi2.ppf([alpha / 2, 1 - alpha / 2], k) - 1))

            for value in (bars['V_peak'] / bars['scale'] ** 2, 10.0):
                low, high = 2, 10**8
                while high - low > 1:
                    n = (low + high) // 2
                    if width(n, value) < b:
                        high = n
                    else:
                        low = n
                assert width(high, value) < b <= width(low, value)
                out.append(
                    {
                        'm': m,
                        'variance': value,
                        'reserve': reserve,
                        'per_site': b,
                        'N': high,
                        'width': width(high, value),
                        'previous': width(low, value),
                        'U': U,
                        'hours_R': high * 0.45 / U / 3600,
                        'hours_2R': high * 0.90 / U / 3600,
                    }
                )
    return out


def piv_subset():
    """Bellani et al., 2026, Eq. 1 and Fig. 8 caption vs campaign totals
    on pp. 5–7. The number of turnover times is not a measured sample size."""
    seconds = 21 * 0.5
    n = seconds * 50 / 0.45
    return {
        'T': seconds,
        'Nturn': n,
        'full_table': 6500,
        'target': 7000,
        'rms_relative_iid_normal': np.sqrt(2 / (n - 1)),
    }
