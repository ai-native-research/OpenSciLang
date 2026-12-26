"""Deterministic tests of peak selection and common variance multipliers.
Only numerical feasibility is tested. No joint error law is assumed.
CC BY 4.0, dainuofei.
"""

import numpy as np
from measure import smits_thesis
from physics import Reference, fixed_grid_range, predict


def peak_box(x, low, high, factor=1.0):
    """Each x may vary between x/factor and x*factor. Values are independent
    boxes. A point can win a tie if its upper value reaches the largest
    compulsory lower value. This test deliberately allows rank changes."""
    must = (x / factor >= 5) & (x * factor <= 40)
    may = (x * factor >= 5) & (x / factor <= 40)
    assert must.any() and np.all(low <= high)
    floor = max(low[must])
    candidates = x[may & (high >= floor)]
    return {
        'low': floor,
        'high': max(high[may]),
        'n': len(candidates),
        'x_first': min(candidates),
        'x_last': max(candidates),
    }


def ranking(hot, sp):
    rows = []
    for a in hot:
        for col in ('', 'c'):
            x, v = a['y' + col], a['v' + col]
            rows.append(
                dict(
                    re=a['re'],
                    test='read_corr' if col else 'read_raw',
                    **peak_box(x, v - 0.0063, v + 0.0063, 1.0048),
                )
            )
        if a['probe'] == 3:
            rows.append(
                dict(
                    re=a['re'],
                    test='bars_raw',
                    **peak_box(a['y'], a['va'] - a['errlo'], a['va'] + a['errhi']),
                )
            )
    for a in sp[:6]:
        x, v = a['y'], a['v']
        rows.append(dict(re=a['re'], test='table2_scenario', **peak_box(x, 0.966 * v, 1.034 * v)))
    return rows


def axes(a):
    """Transfer the two cap positions in Appendix A onto the scale of Fig. 4.7.
    The primary bound retains the small discrepancy in the centre readings."""
    v, w = a['v'], a['vc']
    m = (a['yc'] >= 5) & (a['yc'] <= 40)
    assert np.all(m == ((a['y'] >= 5) & (a['y'] <= 40)))
    assert min(v) > 0 and min(a['yc'][m]) < 15 < max(a['yc'][m])
    return v, w, m, a['va'] - a['errlo'], a['va'] + a['errhi']


def gain_box(a, scope, shift=0.0):
    """Vary each raw ordinate, corrected ordinate and cap ordinate by up
    to shift PDF points, at fixed abscissae. A cap moved outwards allows
    all values for inward moves too. No shift applies to any target."""
    v, w, m, lower, upper = axes(a)
    if scope not in ('window', 'all'):
        raise ValueError(scope)
    k = m if scope == 'window' else np.ones(len(m), bool)
    dv = shift * 9 / (555.093 - 411.056)
    dw = shift * 9 / (571.446 - 426.560)
    db = shift * a['bar_unit_per_pt']
    lower, upper = lower - db, upper + db
    assert np.min(v) > dv and min(lower) > 0
    left = lower / (v + dv) - 1
    right = upper / (v - dv) - 1
    lo, hi = max(left[k]), min(right[k])
    assert -1 < lo < 0 < hi

    def extreme(g, sign):
        small = np.maximum(v - dv, lower / (1 + g))
        large = np.minimum(v + dv, upper / (1 + g))
        assert np.all(small[k] <= large[k] + 1e-12)
        # For either extreme of interest sign*g is positive. Check the
        # common witness against every constrained bar, not just the winner.
        raw = large if sign * g >= 0 else small
        assert min((raw * (1 + g) - lower)[k]) >= -1e-12
        assert min((upper - raw * (1 + g))[k]) >= -1e-12
        return max((w + sign * dw + g * raw)[m])

    ids = np.flatnonzero(k)
    j = ids[np.argmax(left[k])]
    t = ids[np.argmin(right[k])]
    return {
        'scope': scope,
        'n': sum(k),
        'n_peak': sum(m),
        'shift_pt': shift,
        'row_lo': j + 1,
        'row_hi': t + 1,
        'x_lo': a['ya'][j],
        'x_hi': a['ya'][t],
        'g_min': lo,
        'g_max': hi,
        'lower': extreme(lo, -1),
        'upper': extreme(hi, 1),
    }


def critical_shift(a, scope, goal):
    """Bracket the first symmetric ordinate budget that reaches a target.
    The feasible set is nested as the three groups of boxes grow."""

    def fits(z):
        interval = gain_box(a, scope, z)
        return interval['lower'] <= goal <= interval['upper']

    if fits(0.0):
        return [0.0, 0.0]
    lo, hi = 0.0, 1.0
    if not fits(hi):
        return None
    for _ in range(32):
        mid = (lo + hi) / 2
        if fits(mid):
            hi = mid
        else:
            lo = mid
    return [lo, hi]


def gain_witness(pipes, hot, coeff, scope, training):
    # Hold the sampling correction fixed in the main contrast. In a
    # second calculation also cut the template library at the last fit case.
    last = {'BE': 3, 'BF': 4, 'BG': 5}[training]
    result = []
    for a in hot:
        if a['probe'] != 3:
            continue
        r = a['re']
        v, w, m, lower, upper = axes(a)
        k = m if scope == 'window' else np.ones(len(m), bool)
        x = a['yc'][m]
        ref = Reference(pipes, r)
        grid = max(ref.apply('V', x)) - ref.p3
        if r > pipes[last].rt:
            limited = Reference(pipes, r, force=last)
        else:
            limited = ref
        cutoff = max(limited.apply('V', x)) - limited.p3
        row = gain_box(a, scope)
        row.update(
            grid_source=ref.label,
            cutoff_source=limited.label,
            cutoff_shift=cutoff,
        )
        lo, hi = row['g_min'], row['g_max']
        adj = gain_box(a, scope, 0.1)
        recentered = (max(-a['errlo'][k] / v[k]), min(a['errhi'][k] / v[k]))
        row.update(re=r, grid_shift=grid, recentered=recentered, vertical_01pt=adj)
        # For the extrapolated runs also enclose horizontal registration.
        # Pairing, Re and the axes stay fixed. Check that membership cannot
        # change anywhere in this box, on either the raw or corrected grid.
        if ref.label == 'G_fixed':
            factor = 1.0048
            for xx in (a['y'], a['yc']):
                fixed = (xx / factor >= 5) & (xx * factor <= 40)
                possible = (xx * factor >= 5) & (xx / factor <= 40)
                assert np.array_equal(fixed, m) and np.array_equal(possible, m)
            horizontal = fixed_grid_range(pipes[-1], a['yc'], 1 / factor, factor)
            assert horizontal[0] <= grid <= horizontal[1]
            row.update(offset_xbox=horizontal)

        formula = smits_thesis(a['yc'], v, a['L'])
        for name, P in zip(('log', 'pow'), predict(coeff, r)):
            for kind, bias in [('_grid', grid), ('_ideal', 0), ('_cutoff', cutoff)]:
                goal = P + bias
                g = min(((goal - w) / v)[m])
                gf = min(((goal - formula) / v)[m])
                fits = lo <= g <= hi
                moved = (1 + g) * v
                outside = np.maximum.reduce([lower - moved, moved - upper, np.zeros_like(v)])
                peak = (w + g * v)[m]
                assert abs(max(peak) - goal) < 1e-11
                assert abs(max((formula + gf * v)[m]) - goal) < 1e-11
                assert fits == bool((outside[k] <= 1e-12).all())
                assert fits == (row['lower'] <= goal <= row['upper'])
                row[name + kind] = {
                    'goal': goal,
                    'g': g,
                    'g_formula': gf,
                    'fits': bool(fits),
                    'formula_fits': bool(lo <= gf <= hi),
                    'centered_fits': bool(recentered[0] <= g <= recentered[1]),
                    'ratio': g / (lo if g < 0 else hi),
                    'peak_y': x[np.argmax(peak)],
                    'outside': sum(outside[k] > 1e-12),
                    'max_violation': max(outside[k]),
                    'peak_miss': max(0.0, row['lower'] - goal, goal - row['upper']),
                    'first_shift_pt': critical_shift(a, scope, goal),
                    'fits_01pt': bool(adj['lower'] <= goal <= adj['upper']),
                }
                if kind == '_grid' and 'offset_xbox' in row:
                    left, right = horizontal
                    row[name + kind]['miss_xybox'] = max(
                        0.0, adj['lower'] - P - right, P + left - adj['upper']
                    )
        result.append(row)
    return result


def common_gain(hot, rows):
    """Minimax over a SINGLE multiplier constrained by all runs.
    Every residual is strictly increasing. Balance its two extremes or
    clip to the common domain. All experiments stay outside the regression."""
    domain = max(r['g_min'] for r in rows), min(r['g_max'] for r in rows)
    assert domain[0] < 0 < domain[1]
    runs = {q['re']: axes(q) for q in hot if q['probe'] == 3}
    out = {}
    for name in ('log_grid', 'pow_grid'):

        def residuals(g, name=name):
            errors = []
            for row in rows:
                v, w, m, *_ = runs[row['re']]
                errors.append(max((w + g * v)[m]) - row[name]['goal'])
            return np.array(errors)

        a, b = domain
        for _ in range(64):
            mid = (a + b) * 0.5
            e = residuals(mid)
            if min(e) + max(e) > 0:
                b = mid
            else:
                a = mid
        g = (a + b) * 0.5
        e = residuals(g)
        if domain[0] < g < domain[1]:
            assert abs(min(e) + max(e)) < 1e-10
        varying = [row[name] for row in rows]
        out[name] = {
            'domain': domain,
            'g': g,
            'minimax': max(abs(e)),
            'errors': e,
            'needed_max_abs_g': max(abs(u['g']) for u in varying),
            'independent_feasible': all(u['fits'] for u in varying),
            'cap_2pct': all(u['fits'] and abs(u['g']) <= 0.02 for u in varying),
        }
    return out


def suite(pipes, hot, coefficients):
    groups, common = {}, {}
    for training, coeff in coefficients.items():
        for scope in ('window', 'all'):
            key = training + '_' + scope
            rows = gain_witness(pipes, hot, coeff, scope, training)
            groups[key] = rows
            common[key] = common_gain(hot, rows)
    return groups, common


def compact(folder):
    # This route needs no maps: only point-response values on the
    # corrected grids enter the targets. All six benchmark peaks are refitted.
    from fetch import verify
    from measure import hotwire
    from physics import RT, Profile, fit

    verify(folder, subset='bars')
    hot, rows, _ = hotwire(folder)
    profiles = [Profile(folder, j) for j in range(len(RT))]
    coeffs = {
        key: fit(RT[:n], [p.pk['qP'] for p in profiles[:n]])
        for key, n in [('BG', 6), ('BF', 5), ('BE', 4)]
    }
    lookup = {p['re']: p for p in rows}
    delta = lookup[23049]['corr_P'] - lookup[22892]['corr_P']
    print('Corrected peak contrast', round(delta, 6))
    for key, c in coeffs.items():
        print(key, 'gap at 22892', round(abs(np.diff(predict(c, 22892))[0]), 6))
    groups, common = suite(profiles, hot, coeffs)
    print('Re, bars, limiting rows, allowed g in percent, attainable peak')
    for r in groups['BE_all']:
        print(
            r['re'],
            r['n'],
            r['row_lo'],
            r['row_hi'],
            round(100 * r['g_min'], 4),
            round(100 * r['g_max'], 4),
            round(r['lower'], 5),
            round(r['upper'], 5),
        )
    for key, entries in groups.items():
        prints = []
        for k in ('log_grid', 'pow_grid'):
            prints.append(''.join('Y' if item[k]['fits'] else '-' for item in entries))
        print(key, 'log / power in increasing Re:', *prints)
        if key.endswith('_all'):
            cutoff = [
                ''.join('Y' if item[k]['fits'] else '-' for item in entries)
                for k in ('log_cutoff', 'pow_cutoff')
            ]
            print(
                '  Cut templates too, log / power:',
                *cutoff,
                'max change in target',
                round(max(abs(q['cutoff_shift'] - q['grid_shift']) for q in entries), 7),
            )
        if key == 'BE_all':
            print(
                'Failed targets: Re, law, g (%), goal, outside bars, peak miss, critical shift (pt), xy miss'
            )
            for item in entries:
                for k in ('log_grid', 'pow_grid'):
                    q = item[k]
                    if not q['fits']:
                        print(
                            item['re'],
                            k,
                            round(100 * q['g'], 5),
                            round(q['goal'], 6),
                            q['outside'],
                            round(q['peak_miss'], 6),
                            round(q['first_shift_pt'][1], 6),
                            round(q['miss_xybox'], 6),
                        )
    for k, r in common['BG_all'].items():
        print(
            k,
            'minimax, common g, required varying cap',
            r['minimax'],
            r['g'],
            r['needed_max_abs_g'],
        )


if __name__ == '__main__':
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error('Do not disable assertions.')
    compact(args.data)
