"""Forward comparisons with a finite sensor and observed sampling sites.
CC BY 4.0, dainuofei. Numerical assumptions are detailed in README.md.
"""

import numpy as np
from physics import RT, Reference, fixed_grid_range, interpolate, ldv_at, peak, predict


def evaluate(ref, x, L=0.0, method='spline', wall=False, nonzero_only=False):
    if nonzero_only:
        v = sum(w * interpolate(q.y, q.E.sum(axis=1), x, method) for q, w in ref.cases)
    else:
        v = ref.apply('V', x, method)
    delta = ref.apply('loss', L, x, method, wall) if L else np.zeros_like(v)
    assert np.all(delta >= 0) and np.all(v > delta)
    return v, delta


def sample(pipes, row, hardware, coeff):
    """Point-sampled DNS at the experimental x grid, /then/ wire response.
    A corrected measurement is never compared to a filtered prediction."""
    r = row['re']
    ref = Reference(pipes, r)
    x, y = row['y'], row['v']
    L = row.get('L', 0.0)
    t = (x >= 5) & (x <= 40)
    x, y = x[t], y[t]
    unit = {
        'device': hardware,
        're': r,
        'dns': ref.label,
        'L': L if L else None,
        'reference_P3': ref.p3,
        'n': len(x),
    }
    if not len(x):
        return dict(**unit, status='empty')
    p = peak(x, y)
    j = p['idx']
    v, d = evaluate(ref, x, L)
    blank = peak(x, v)
    rec = dict(
        **unit,
        status=p['status'],
        point_y=blank['y'],
        point_P=blank['P'],
        point_status=blank['status'],
        at_exp_y=x[j],
        point_at_exp_y=v[j],
        grid_offset=blank['P'] - ref.p3,
    )
    if L:
        q = peak(x, v - d)
        rec.update(
            wire_y=q['y'],
            wire_P=q['P'],
            wire_status=q['status'],
            wire_at_exp_y=(v - d)[j],
            D_at_exp_y=d[j],
            loss_of_max=blank['P'] - q['P'],
            loss15=ref.apply('slice15', L),
        )
    if hardware == 'CIC-HW':
        xc, vc = row['yc'], row['vc']
        pc = peak(xc, vc)
        a = xc[(xc >= 5) & (xc <= 40)]
        w = ref.apply('V', a)
        ps = peak(x, y + d)
        rec.update(
            lift_y=ps['y'],
            lift_P=ps['P'],
            lift_minus_corr=ps['P'] - pc['P'],
            n_corr=len(a),
            corr_at=pc['y'],
            point_P_corr=max(w),
            point_y_corr=a[np.argmax(w)],
            grid_offset_corr=max(w) - ref.p3,
            point_at_corr=ref.apply('V', pc['y']),
            raw_minus_wire_template=p['P'] - q['P'],
            corr_minus_point_template=pc['P'] - max(w),
        )
        # Replace only the peak level of the DNS template; no shape fit to data.
        z = predict(coeff, r) + q['P'] - ref.p3
        rec.update(law_log_wire=z[0], law_pow_wire=z[1])
    elif p['status'] == 'bracketed':
        rec['corr_minus_point_template'] = p['P'] - blank['P']
    if p['status'] == 'bracketed':
        ycorr = pc['P'] if hardware == 'CIC-HW' else p['P']
        goal = predict(coeff, r) + rec.get('grid_offset_corr', rec['grid_offset'])
        rec.update(corr_minus_log_grid=ycorr - goal[0], corr_minus_pow_grid=ycorr - goal[1])
    return rec


def wire_offset(
    pipes,
    row,
    force=None,
    factor=1.0,
    method='spline',
    wall=False,
    nonzero_only=False,
    mode='grid',
):
    x = row['y']
    v = row['v']
    ref = Reference(pipes, row['re'], force)
    L = row['L'] * factor
    t = (x >= 5) & (x <= 40)
    x, v = x[t], v[t]
    u, d = evaluate(ref, x, L, method=method, wall=wall, nonzero_only=nonzero_only)
    if mode == 'y15':
        return np.interp(15, x, v), ref.apply('V', 15) - ref.apply('slice15', L) - ref.p3
    if mode == 'observed_site':
        # Hold at the raw maximum instead of reselecting the model maximum.
        j = np.argmax(v)
        return v[j], u[j] - d[j] - ref.p3
    key = 'qP' if mode == 'vertex' else 'P'
    return peak(x, v)[key], peak(x, u - d)[key] - ref.p3


def pairs(pipes, hot, coeff):
    """Short minus long. Positive excess = expected drop exceeds observed drop."""
    result, tests = [], []
    source = {r['re']: r for r in hot}
    cases = [
        ('main', {}),
        ('linear', {'method': 'linear'}),
        ('pchip', {'method': 'pchip'}),
        ('wall_radius', {'wall': True}),
        ('omit_mode0', {'nonzero_only': True}),
        ('L90', {'factor': 0.90}),
        ('L110', {'factor': 1.10}),
        ('figure_L', {}),
        ('y15', {'mode': 'y15'}),
        ('vertex', {'mode': 'vertex'}),
        ('observed_site', {'mode': 'observed_site'}),
    ]
    for i, q in enumerate(pipes):
        cases.append((q.name + '_fixed', {'force': i}))
    for longer in hot:
        if longer['probe'] == 3:
            continue
        a = source[longer['ref']]
        b = longer
        r, s = a['re'], b['re']
        dp = predict(coeff, r) - predict(coeff, s)
        pc = [peak(q['yc'], q['vc'])['P'] for q in (a, b)]
        for label, param in cases:

            def with_length(p, label=label):
                L = p['legend_L'] if label == 'figure_L' else p['L']
                return dict(p, L=L)

            left, right = with_length(a), with_length(b)
            va, da = wire_offset(pipes, left, **param)
            vb, db = wire_offset(pipes, right, **param)
            expected = dp + da - db
            obs = va - vb
            row = {
                'short': r,
                'long': s,
                'test': label,
                'Ls': left['L'] * param.get('factor', 1),
                'Ll': right['L'] * param.get('factor', 1),
                'raw_drop': obs,
                'template_drop': da - db,
                'pred_log': expected[0],
                'pred_pow': expected[1],
                'excess_log': expected[0] - obs,
                'excess_pow': expected[1] - obs,
            }
            tests.append(row)
            if label == 'main':
                result.append(
                    dict(
                        **row,
                        delta_re_pct=100 * (s / r - 1),
                        corr_long_minus_short=pc[1] - pc[0],
                        corr_excess_log=pc[1] - pc[0] + dp[0],
                        corr_excess_pow=pc[1] - pc[0] + dp[1],
                        gap_at_short=abs(np.diff(predict(coeff, r))[0]),
                    )
                )
    for row in result:
        by = {p['test']: p['excess_log'] for p in tests if p['long'] == row['long']}
        row['excess_log_legend'] = by['figure_L']
        for name, labels in [
            ('DNS', [q.name + '_fixed' for q in pipes]),
            ('length', ['L90', 'L110']),
            ('sites', ['observed_site', 'y15', 'vertex']),
            ('technical', ['linear', 'pchip', 'wall_radius', 'omit_mode0']),
        ]:
            row[name + '_min'] = min(by[k] for k in labels)
            row[name + '_max'] = max(by[k] for k in labels)
    return result, tests


def ldv(pipes, points):
    # Use Fig. 4 and the case with two definitions of L in Fig. 3.
    out = []
    for a in points:
        ref = Reference(pipes, a['re_group'])
        x, L = a['yraw'], a['L']
        p = ldv_at(ref, x, L)
        s = ldv_at(ref, x, L, 128)
        u = ldv_at(ref, x, L * 0.9)
        v = ldv_at(ref, x, L * 1.1)
        xfactor = 10 ** (3 / (164.45 if 'boundary' in a else 349.5))
        left = ldv_at(ref, x / xfactor, L)
        right = ldv_at(ref, x * xfactor, L)
        out.append(
            dict(
                **a,
                dns=ref.label,
                **p,
                raw_minus_disk=a['Praw'] - p['disk'],
                disk_left3px=left['disk'],
                disk_right3px=right['disk'],
                corr_minus_point=a['Pcorr'] - ref.apply('V', a['ycorr']),
                quad_delta=s['disk'] - p['disk'],
                disk90=u['disk'],
                disk110=v['disk'],
            )
        )
    return out


def span(pipes, w17, b26):
    out = []
    for yr, rows in [(2017, w17), (2026, b26)]:
        for a in rows:
            r = a['re'] if yr == 2017 else a['table_re']
            ref = Reference(pipes, r)
            v = ref.apply('V', 15)
            dz = ref.apply('slice15', a['Z'])
            p = {
                'year': yr,
                're': r,
                'dns': ref.label,
                'depth': a['Z'],
                'point15': v,
                'depth_only15': v - dz,
                'depth_loss': dz,
                'half_depth_loss': ref.apply('slice15', a['Z'] * 0.5),
            }
            if yr == 2017:
                # Willert et al. pp.3–4: physical sheet 300 +/- 100 um.
                p.update(
                    loss200um=ref.apply('slice15', a['Z'] * 2 / 3),
                    loss400um=ref.apply('slice15', a['Z'] * 4 / 3),
                )
                x = a['y']
                p.update(
                    y=x,
                    point_at_y=ref.apply('V', x),
                    depth_only_at_y=ref.apply('V', x) - ref.apply('loss', a['Z'], x),
                    axis_loss_est=v * a['filter_loss_pct'] / 100,
                )
            out.append(p)
    return out


def resolution(coeff, pipes, hot):
    out = []
    for r in (
        12054.5,
        14300,
        14768,
        18779,
        19918,
        20250,
        20750,
        22220,
        22892,
        23049,
        24000,
        27983,
        30969,
        31086,
        36400,
        37558,
        37690,
        39935,
        44700,
        45500,
        68160,
        68370,
        98190,
    ):
        a, b = predict(coeff, r)
        out.append({'re': r, 'log': a, 'pow': b, 'gap': a - b, 'half_gap': abs(a - b) / 2})
    design = []
    for r in (15484.5, 18779):
        a, b = predict(coeff, 2 * r) - predict(coeff, r)
        L = r * 500 / 450000
        ds = [p.slice15(L) for p in pipes]
        # Use the upper run's measured sites for both endpoints of a design.
        target = next(a for a in hot if a['re'] == 2 * r)
        x = target['y']
        x = x[(5 <= x) & (x <= 40)]
        off = [max(p.V(x) - p.loss(L, x)) - p.pk['qP'] for p in pipes]
        dl = [max(pipes[-1].V(x) - p.loss(L, x)) for p in pipes]
        design.append(
            {
                'lo': r,
                'hi': 2 * r,
                'L': L,
                'delta_log': a,
                'delta_pow': b,
                'gap': a - b,
                'budget_pair': (a - b) / 2,
                'budget_each': (a - b) / 4,
                'wire_spread': max(ds) - min(ds),
                'sites': len(x),
                'offset_spread': np.ptp(off),
                'fixed_G_spread': np.ptp(dl),
            }
        )
    return out, design


def almost_matched(coeff, pipes, hot):
    """Two observed Re increments with a similar change in wire length.
    Do not use this exploratory selection as a fit or a significance test."""
    source = {r['re']: r for r in hot}
    out = []
    for low, high in [(6510, 14768), (14458, 30969)]:
        a, b = source[low], source[high]
        v0, d0 = wire_offset(pipes, a)
        v1, d1 = wire_offset(pipes, b)
        p0, p1 = [peak(q['yc'], q['vc'])['P'] for q in (a, b)]
        A, B = predict(coeff, high) - predict(coeff, low)
        out.append(
            {
                'lo': low,
                'hi': high,
                'L0': a['L'],
                'L1': b['L'],
                'raw': v1 - v0,
                'corr': p1 - p0,
                'shift': d1 - d0,
                'log_raw': A + d1 - d0,
                'pow_raw': B + d1 - d0,
                'log_ideal': A,
                'pow_ideal': B,
            }
        )
    return out


def consistency_floor(hot, matched, coeff):
    """For group-specific unrestricted additive offsets, min_b max_i |r_i-b|
    equals half the range of r. Compute separately for raw and corrected panels.
    The result bounds the required *joint* discrepancy, not an error bar on an
    individual probe. No calibration offset is carried to another group."""
    rows = []
    for short in sorted({q['ref'] for q in hot}):
        ids = [j for j, q in enumerate(hot) if q['ref'] == short]
        if len(ids) < 2:
            continue
        for stage in ('raw', 'corr', 'corr_grid', 'corr_raw_grid'):
            signals = []
            for j in ids:
                q = hot[j]
                f = matched[j]
                if stage == 'raw':
                    py = peak(q['y'], q['v'])['P']
                    expected = predict(coeff, q['re']) + f['wire_P'] - f['reference_P3']
                else:
                    py = peak(q['yc'], q['vc'])['P']
                    expected = predict(coeff, q['re'])
                    if stage == 'corr_grid':
                        expected += f['grid_offset_corr']
                    if stage == 'corr_raw_grid':
                        expected += f['grid_offset']
                signals.append(py - expected)
            u = np.array(signals)
            mid = 0.5 * (u.max(axis=0) + u.min(axis=0))
            rad = 0.5 * np.ptp(u, axis=0)
            np.testing.assert_allclose(rad, np.max(abs(u - mid), axis=0), atol=1e-13)
            rows.append(
                {
                    'short': short,
                    'stage': stage,
                    'n': len(ids),
                    'floor_log': rad[0],
                    'floor_pow': rad[1],
                    'half_gap': abs(np.diff(predict(coeff, short))[0]) / 2,
                    'range_low': hot[ids[u[:, 0].argmin()]]['re'],
                    'range_high': hot[ids[u[:, 0].argmax()]]['re'],
                    'range_low_pow': hot[ids[u[:, 1].argmin()]]['re'],
                    'range_high_pow': hot[ids[u[:, 1].argmax()]]['re'],
                }
            )
    return rows


def facilities(pipes, s, l, h, coeff):
    """Exploratory matches to bracketed Superpipe rows within a factor 1.06.
    Only author-corrected columns enter, always with their own sampling grids."""
    other = [(f'LDV-{year}', q, q['y'], q['v']) for year in (2022, 2023) for q in l[year]]
    other += [('CIC-250', q, q['yc'], q['vc']) for q in h if q['probe'] == 3]
    out = []
    for sp in s:
        if peak(sp['y'], sp['v'])['status'] != 'bracketed':
            continue
        r = sp['re']
        a = Reference(pipes, r)
        x, v = sp['y'], sp['v']
        for device, q, y, w in other:
            t = q['re']
            if max(t / r, r / t) > 1.06:
                continue
            b = Reference(pipes, t)

            def at(grid, z, method):
                if method == 'at15':
                    assert grid[0] <= 15 <= grid[-1]
                    return np.interp(15, grid, z)
                return peak(grid, z)[method]

            for name in ['P', 'qP', 'at15']:
                # Limit the data before sampling the DNS at high Re; the
                # profile files also contain points outside the G pipe.
                tx = (x >= 3) & (x <= 100)
                ty = (y >= 3) & (y <= 100)
                x1, y1 = x[tx], y[ty]
                obs = at(y1, w[ty], name) - at(x1, v[tx], name)
                off = at(y1, b.apply('V', y1), name) - b.p3 - at(x1, a.apply('V', x1), name) + a.p3
                pred = predict(coeff, t) - predict(coeff, r) + off
                out.append(
                    {
                        'sp': r,
                        'device': device,
                        'other': t,
                        'method': name,
                        'observed': obs,
                        'sampling': off,
                        'log': pred[0],
                        'pow': pred[1],
                        'residual_log': obs - pred[0],
                        'residual_pow': obs - pred[1],
                    }
                )
    return out


def friction_bounds(hot, bars, coeff, pipes):
    """Change u_tau only. Enclose the peak for the full interval of q,
    allowing both re-selection and changing window membership. The comparison
    is first to F(q*Re) itself. For the higher run also enclose the
    effect of sampling on this changing grid, conditional on fixed G."""
    from measure import smits_thesis

    runs = {a['re']: a for a in hot}
    out = []
    for item in bars:
        r = item['re']
        h = runs[r]
        x, v, L = h['yc'], h['v'], h['L']
        # Slightly pad the spread in the inferred d (vector coordinates).
        d = item['components']['d'] + 0.00006
        lo, hi = 1 - d, 1 + d
        always = (lo * x >= 5) & (hi * x <= 40)
        ever = (hi * x >= 5) & (lo * x <= 40)
        assert np.any(always) and x[0] < 15 / hi and x[-1] > 15 / lo
        A = lambda z: 6.13 * np.tanh(0.056 * z) * np.tanh(0.0086 * z + 0.0126)
        f = lambda t: (15 + np.log(2)) / np.logaddexp(15, t)
        offsets = {}
        if lo * r > RT[-1]:
            shifts = fixed_grid_range(pipes[-1], x, lo, hi)
            offsets = {'grid_offset_lo': shifts[0], 'grid_offset_hi': shifts[1]}
        for den in ('linear15', 'maximum'):
            if den == 'linear15':
                sites = np.r_[15 / hi, x[(x >= 15 / hi) & (x <= 15 / lo)], 15 / lo]
                ref = np.interp(sites, x, v)
            else:
                ref = np.array([v[always].max(), v[ever].max()])
            # Before correction V -> v/q². After correction the q² cancels
            # in v / v(15/q). A(qL) increases; f(qx) decreases.
            lower = v / hi**2 + v * A(lo * L) * f(hi * x) / max(ref)
            upper = v / lo**2 + v * A(hi * L) * f(lo * x) / min(ref)
            p0, p1 = max(lower[always]), max(upper[ever])
            a, b = predict(coeff, lo * r), predict(coeff, hi * r)
            trial = []
            for q in np.linspace(lo, hi, 101):
                par = None if den == 'linear15' else peak(q * x, v / q**2)['P']
                P = peak(q * x, smits_thesis(q * x, v / q**2, q * L, at15=par))['P']
                assert p0 - 1e-10 <= P <= p1 + 1e-10
                trial.append(P)
            out.append(
                dict(
                    re=r,
                    denominator=den,
                    d=d,
                    always=sum(always),
                    ever=sum(ever),
                    **offsets,
                    P_lo=p0,
                    P_hi=p1,
                    log_lo=a[0],
                    log_hi=b[0],
                    pow_lo=a[1],
                    pow_hi=b[1],
                    at_low=trial[0],
                    at_high=trial[-1],
                    center=trial[50],
                    min_log_distance=max(0, a[0] - p1, p0 - b[0]),
                    min_pow_distance=max(0, a[1] - p1, p0 - b[1]),
                )
            )
    return out


def selection(coeff, high, avg):
    """Counterfactual inclusion of half-filled marks, not recommended data.
    Monotonic fitted curves imply endpoint bounds on the decision midpoint."""
    r = high[-1]['re_group']
    assert r == 20750 and [v['case'] for v in high[-3:]] == [1, 2, 3]
    p = np.array([q['Pcorr'] for q in high[-3:]])
    eq16, eq17 = 0.72 * np.log(r) + 3.01, 46 * (0.25 - 0.44 * r ** (-0.25))
    alternative = eq17 * (1 + avg[-1]['deviation'])
    law = predict(coeff, r)
    mid = [np.mean(predict(coeff, r * s)) for s in (0.97, 1.03)]
    eps = 3 / 59.5

    def test(heights):
        return [
            {'keep': k, 'mean': np.mean(heights[:k]), 'distances': abs(np.mean(heights[:k]) - law)}
            for k in (1, 2, 3)
        ]

    # Weight t shared equally between the two grey marks. Distances
    # cross precisely at the midpoint if the law levels differ.
    crossover = (p[0] - np.mean(law)) / (p[0] - np.mean(p[1:]))
    return {
        're': r,
        'eq16': eq16,
        'eq17': eq17,
        'rome': law,
        'mid_range': mid,
        'figure8a': test(p),
        'figure8b': test(alternative),
        'gray_weight': crossover,
        'mean3_max': np.mean(p) + eps,
        'first_min': p[0] - eps,
        'half_range': np.ptp(p) / 2,
        # Unknown split of the weight t between the two grey points.
        'log_if_below': (p[0] - eps - mid[1]) / (p[0] - min(p[1:])),
        'pow_if_above': (p[0] + eps - mid[0]) / (p[0] - max(p[1:])),
        'outside': [q['archive_re'] for q in avg if abs(q['archive_minus_avg']) > q['bar']],
    }


def nonexchangeable_bars(coeff, w, avg):
    """Illustrate the effect of assigning different published uncertainties
    to the same point. These are deliberately not statistical tests."""
    p = w[0]
    q = avg[3]
    v = p['P']
    a = p['rms_pct_above1mm'] / 100
    return {
        'willert': {
            're': p['re'],
            'bounds': [v - p['dP'], v + p['dP']],
            'rms_as_variance': [v * (1 - a) ** 2, v * (1 + a) ** 2],
            'predicted': predict(coeff, p['re']),
        },
        'ono': {
            're': q['re_F9'],
            'bounds': [q['Pavg'] - q['bar'], q['Pavg'] + q['bar']],
            'predicted': predict(coeff, q['re_F9']),
            'deficit3px': q['Pavg']
            - q['bar']
            - 3 * 6 / 584.5
            - predict(coeff, q['re_F9'] * 10 ** (3 / 309)),
        },
    }
