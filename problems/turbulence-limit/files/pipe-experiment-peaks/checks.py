"""Post-export regression tests for the pinned inputs and reported numbers.
No re-extraction or network. Keep the local outputs if a test fails.
CC BY 4.0, dainuofei.
"""

import argparse
import csv
import json
from math import isclose, log
from pathlib import Path


def close(a, b, tol=2e-8):
    assert isclose(a, b, rel_tol=0, abs_tol=tol), (a, b)


def profiles(d):
    sp, ld, w = d['Superpipe'], d['HiReff'], d['Fiorini']
    assert [p['status'] for p in sp] == ['bracketed'] * 6 + ['edge', 'edge', 'empty']
    assert sum(x['total'] for x in sp + ld) == 1144
    assert all(p['P'] == p['projected_P'] for p in ld)
    assert sum(p['below_test_speed'] for p in ld[:9]) == 5
    assert [p['re'] for p in ld[9:] if abs(p['nominal_pct']) >= 1.5] == [4284, 8837]
    for year, omit in [(2022, 2952), (2023, 4284)]:
        group = [p for p in ld if p['year'] == year]

        def overlap(keep):
            return max(p['D_lo'] for p in keep) <= min(p['D_hi'] for p in keep)

        assert not overlap(group)
        assert [r['re'] for r in group if overlap([p for p in group if p != r])] == [omit]
    assert sum(z['paired'] for z in d['version_matches']) == 59
    for group, prefix in [(d['DNS'], ''), (sp, ''), (ld, ''), (w, 'raw_'), (w, 'corr_')]:
        for p in group:
            if p[prefix + 'status'] == 'bracketed':
                assert all(
                    p[prefix + k] == p[prefix + win + k]
                    for k in ['y', 'P']
                    for win in ['w3_30_', 'w8_25_', 'w5_100_']
                )
    assert sum(a['raw_total'] for a in w) == 483
    assert all(r['raw_status'] == r['corr_status'] == 'bracketed' for r in w)
    sensors = [s for s in d['sensors'] if s['device'] == 'CIC-HW']
    assert len(sensors) == len(w) == 11
    for p, q in zip(w, sensors):
        assert p['re'] == q['re'] and (p['raw_n'], p['corr_n']) == (q['n'], q['n_corr'])
        close(q['point_P_corr'] - q['reference_P3'], q['grid_offset_corr'])
        close(p['corr_P'] - q['point_P_corr'], q['corr_minus_point_template'])
    assert [(s['re'], s['n'], s['n_corr']) for s in sensors if s['n'] != s['n_corr']] == [
        (22220, 16, 15)
    ]
    for r in d['Fiorini_checks']:
        assert r['max_err_vmax'] < r['max_err'] < min(r['max_err_wrong'], r['max_err_print'])
        if 'max_err_legend' in r:
            assert r['max_err'] < r['max_err_legend']
        if 'dA_V' in r:
            assert max(r['dA_V'], r['dA_logy']) < 0.00025
    t = [r for r in d['ranking'] if r['test'].startswith('read_')]
    assert len(t) == 22 and sum(r['n'] > 1 for r in t) == 5
    assert next(r for r in d['ranking'] if r['re'] == 37558 and r['test'] == 'bars_raw')['n'] == 14
    for row in d['timing']:
        key = f"T{row['Tcaption']}_div"
        assert row[key + '1']['max_abs_ratio'] < 0.0001 < row[key + '2']['max_abs_ratio']
        assert row['components']['max_rss_own_center'] < 0.0002
        assert row['components']['d_maxdev'] < 0.00006
    print('Profiles, grids, time convention, centres, alternative windows and probe lengths OK.')


def targets(d):
    hot = {r['re']: r['corr_P'] for r in d['Fiorini']}
    pair = hot[23049] - hot[22892]
    span = max(p['P'] for p in d['Bellani_Fig8']) - min(p['P'] for p in d['Bellani_Fig8'])
    for r, x in [(22892, pair), (44700, span)]:
        row = next(v for v in d['laws'] if v['re'] == r)
        assert row['gap'] < row['gap_BF'] < x < row['gap_BE']
    for s in d['floors']:
        if (s['short'], s['stage']) in [(22892, 'corr'), (22892, 'corr_grid'), (30969, 'raw')]:
            for law in ('log', 'pow'):
                if s['training'] != 'BF':
                    assert (s['floor_' + law] > s['half_gap']) == (s['training'] == 'BG')
    assert len(d['gains']) == 6
    for key, group in d['gains'].items():
        train, scope = key.split('_')
        a, b, c, e = d['coeff_' + train]
        assert len(group) == 5 and sum(s['n'] for s in group) == (224 if scope == 'all' else 83)
        for j, s in enumerate(group):
            r = s['re']
            assert s['scope'] == scope and s['lower'] <= hot[r] <= s['upper']
            if scope == 'all':
                assert s['row_lo'] == s['row_hi'] == s['n']
                z = d['gains'][train + '_window'][j]
                assert z['lower'] <= s['lower'] <= s['upper'] <= z['upper']
            shifts = {'grid': s['grid_shift'], 'ideal': 0, 'cutoff': s['cutoff_shift']}
            assert s['grid_source'] == ('FG' if j == 0 else 'G_fixed')
            if train == 'BG':
                assert s['cutoff_source'] == s['grid_source']
            else:
                assert s['cutoff_source'] == train[-1] + '_fixed'
            for law, level in [('log', a + b * log(r)), ('pow', c - e * r ** (-0.25))]:
                for grid, bias in shifts.items():
                    p = s[law + '_' + grid]
                    close(level + bias, p['goal'])
                    ok = key != 'BE_all' or j < 3
                    assert ok == p['fits'] == p['centered_fits'] == p['formula_fits']
                    assert ok == (p['outside'] == 0) == (p['peak_miss'] == 0)
                    assert ok == (s['g_min'] <= p['g'] <= s['g_max'])
                    assert p['fits_01pt'] == (ok or j == 3)
                    assert p['fits_01pt'] == (p['first_shift_pt'][1] < 0.1)
        delta = max(abs(s['cutoff_shift'] - s['grid_shift']) for s in group)
        close(delta, {'BE': 0.00699, 'BF': 0.00270, 'BG': 0.0}[train], 1e-5)
    tail = d['gains']['BE_all'][3:]
    for k in ('log_grid', 'pow_grid'):
        assert tail[0][k]['miss_xybox'] == 0 and tail[1][k]['miss_xybox'] > 0.015
    assert [[r[k + '_grid']['outside'] for k in ('log', 'pow')] for r in tail] == [
        [3, 14],
        [20, 17],
    ]
    for law in ('log', 'pow'):
        key = law + '_grid'
        s = d['common_gain']['BG_all'][key]
        assert s['independent_feasible'] and s['cap_2pct'] == (law == 'log')
        close(max(s['errors']), s['minimax'])
        close(min(s['errors']), -s['minimax'])
        assert s['minimax'] > 0.16
    for r in d['friction_bounds']:
        if r['re'] == 37558:
            assert r['always'] == r['ever'] == 18
            assert r['pow_hi'] < r['P_lo'] < r['P_hi'] < r['log_lo']
    print('Both contrast reversals, 180 target tests, common gain and friction constraints OK.')


def reuse(d):
    tests = d['Ono_Fig7_registration']
    assert sum(t['hits'] for t in tests) == 248 and sum(t['control'] for t in tests) == 27
    old, new = d['Ono23_ring']
    assert (
        old['hits'] == [12, 7, 6]
        and new['hits'] == [23] * 3
        and old['down35'] == new['down35'] == 0
    )
    # Give a quarter of the weight to the two excluded marks together.
    # Use digitized readings, not the stored switching points.
    v1, v2, v3 = [r['Pcorr'] for r in d['Ono_Fig8_high'][-3:]]
    weighted = (6 * v1 + v2 + v3) / 8
    close(weighted, 9.75105042)
    for train in ('BG', 'BF', 'BE'):
        q = d['selection'][train]
        assert q['outside'] == [990, 2952, 14300]
        assert q['mean3_max'] < min(q['mid_range']) <= max(q['mid_range']) < q['first_min']
        safety = 0.20 if train == 'BG' else 0.14
        assert safety < q['log_if_below'] < q['gray_weight'] < q['pow_if_above'] < 0.40
        left, right = q['rome']
        assert left > right
        close(v1 + q['gray_weight'] * ((v2 + v3) / 2 - v1), (left + right) / 2)
        assert (abs(weighted - left) < abs(weighted - right)) == (train == 'BG')
        for section in ('figure8a', 'figure8b'):
            a, _, b = q[section]
            assert a['distances'][0] < a['distances'][1] and b['distances'][0] > b['distances'][1]
    assert max(abs(r['quad_delta']) for fig in (3, 4) for r in d[f'Ono_Fig{fig}_LDV']) < 1e-6
    assert max(abs(r['reP'] / r['re'] - 1) for r in d['Willert']) < 0.0002
    assert [q['both'] for q in d['Willert_Superpipe']] == [43, 39, 0]
    assert [a['hits'] for a in d['Bellani_HW_check']] == [18, 18, 0, 0]
    assert len(d['Bellani_crosses']) == 6
    assert min(r['rms_diff_F6'] for r in d['Bellani_Fig8']) > 0.18
    for cut in (70, 120, 170):
        scores = sorted((r['hits'], r['source']) for r in d['Ono_CIC'] if r['cut'] == cut)
        assert scores[-1][1] == '11708' and scores[-1][0] > 260 and scores[-2][0] <= 64
    print('Re-use, thresholds, symbol controls and selection scenarios OK.')


def other(d):
    low, high = d['NBS']['cases']
    assert low['max_peak_3px'] < 6.89 and d['NBS']['low_bound']['lower'] > 7.59965
    assert d['NBS']['separate']['low_cross']['re'] < 1000
    assert 0.021 < d['NBS']['separate']['high_inches'] < 0.0215
    for r in (low, high):
        a, b = r['re_corners']
        assert r['re_3px_box'][0] < a < r['re'] < b < r['re_3px_box'][1]
    assert all(r['width'] < r['per_site'] <= r['previous'] for r in d['planning'])
    print('NBS numerical comparison and integer sample-size brackets OK. Run proof.py separately.')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('output', type=Path, help='directory written by analyse.py')
    args = ap.parse_args()
    if not __debug__:
        ap.error('Do not disable assertions.')
    data = json.loads((args.output / 'audit.json').read_text(encoding='utf-8'))
    for test in (profiles, targets, reuse, other):
        test(data)
    for name, n in [
        ('trace', 227),
        ('gain_tests', 180),
        ('pairs', 6),
        ('nstap', 9),
        ('hotwire', 11),
        ('ldv', 18),
        ('sensors', 38),
        ('piv', 18),
        ('ldv_model', 15),
    ]:
        with (args.output / (name + '.csv')).open(encoding='utf-8', newline='') as f:
            assert len(list(csv.DictReader(f))) == n, name
    print('Nine local CSV row counts OK.')
