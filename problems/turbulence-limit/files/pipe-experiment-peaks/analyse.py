"""Rebuild all derived outputs. See README.md. CC BY 4.0, dainuofei."""

import argparse
import csv
import json
from pathlib import Path

import bounds
import compare
import digitize
import laufer
import measure
import numpy as np
import timing
from fetch import verify
from physics import RT, Pipe, fit, predict, self_test


def dump_csv(f, rows):
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with f.open('w', encoding='utf-8', newline='') as fp:
        writer = csv.DictWriter(fp, fieldnames=keys, lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    k: f'{v:.8g}' if isinstance(v, (float, np.floating)) else v
                    for k, v in row.items()
                }
            )


def serial(obj):
    if isinstance(obj, np.ndarray):
        return serial(obj.tolist())
    if isinstance(obj, (list, tuple)):
        return [serial(v) for v in obj]
    if isinstance(obj, dict):
        return {k: serial(v) for k, v in obj.items()}
    if isinstance(obj, np.generic):
        obj = obj.item()
    if isinstance(obj, float):
        return float(f'{obj:.11g}')
    return obj


def build(src):
    verify(src)
    self_test()
    pipes = [Pipe(src, i) for i in range(len(RT))]
    dns = [p.audit() for p in pipes]
    coeff = fit(RT, [p.pk['qP'] for p in pipes])
    gridfit = fit(RT, [p.pk['P'] for p in pipes])
    fitBE = fit(RT[:4], [p.pk['qP'] for p in pipes[:4]])
    fitBF = fit(RT[:5], [p.pk['qP'] for p in pipes[:5]])
    # B–E is a training-range sensitivity. F and G were already known.
    be = []
    for case in dns[4:]:
        a, b = predict(fitBE, case['re'])
        be.append(
            {
                'case': case['case'],
                're': case['re'],
                'log': a,
                'pow': b,
                'err_log': abs(a - case['qP']),
                'err_pow': abs(b - case['qP']),
            }
        )
    s, srows = measure.superpipe(src)
    l, lrows, match = measure.hireff(src)
    h, hrows, hchecks = measure.hotwire(src)
    w, piv_settings, c6, d7, c8, chk, crosses = measure.piv(src, h)
    o, o8, o4, test = digitize.ono(src / 'ono.pdf', l[2022])
    for row, m in zip(o, lrows[:9]):
        row['archive_re'] = m['re']
        row['archive_minus_avg'] = m['P'] - row['Pavg']
    hot = [compare.sample(pipes, row, "CIC-HW", coeff) for row in h]
    sp = [compare.sample(pipes, row, "Superpipe", coeff) for row in s]
    ld = [
        compare.sample(pipes, row, "Hi-Reff-" + str(year), coeff)
        for year in (2022, 2023)
        for row in l[year]
    ]
    pair, tests = compare.pairs(pipes, h, coeff)
    registration, backref, rings = digitize.ono23(src / 'ono23.pdf', l, o)
    o3, o10, rep = digitize.ono3_10(src / 'ono.pdf', o8, o, srows, w)
    ldv3 = compare.ldv(pipes, o3)
    ldv = compare.ldv(pipes, o4)
    piv = compare.span(pipes, w, piv_settings)
    law, design = compare.resolution(coeff, pipes, h)
    for row in law:
        row['gap_grid'] = float(-np.diff(predict(gridfit, row['re']))[0])
        for name, params in [('BE', fitBE), ('BF', fitBF)]:
            row['gap_' + name] = abs(np.diff(predict(params, row['re']))[0])
    nearly = compare.almost_matched(coeff, pipes, h)
    bars = timing.audit(src / 'fior.pdf', h)
    coefficients = {'BG': coeff, 'BF': fitBF, 'BE': fitBE}
    gain_sets, common = bounds.suite(pipes, h, coefficients)
    floors = [
        dict(training=name, **a)
        for name, c in coefficients.items()
        for a in compare.consistency_floor(h, hot, c)
    ]
    # Post-export checks.py tests empirical conclusions separately. This
    # preserves the numerical diagnostics even if an expectation fails.
    return serial(
        {
            'vector_sensitivity': digitize.axis_budget(),
            'NBS': laufer.forward(laufer.reconstruct(src), pipes),
            'CoSma': measure.cosma(src),
            'DNS': dns,
            'coeff_BG': coeff,
            'coeff_grid': gridfit,
            'coeff_BE': fitBE,
            'coeff_BF': fitBF,
            'BE_control': be,
            'Superpipe': srows,
            'HiReff': lrows,
            'version_matches': match,
            'Ono_Fig7_registration': test,
            'Ono_Fig9': o,
            'Ono_CIC': digitize.ono_cic(src, w),
            'selection': {k: compare.selection(c, o8, o) for k, c in coefficients.items()},
            'bar_scenarios': compare.nonexchangeable_bars(coeff, w, o),
            'Ono_Fig8_high': o8,
            'Ono23_Fig2_registration': registration,
            'Ono23_Fig3': backref,
            'Ono23_ring': rings,
            'Ono_Fig3_LDV': ldv3,
            'Ono_Fig4_LDV': ldv,
            'Ono_Fig10': o10,
            'Ono_Fig10_repeats': rep,
            'Fiorini': hrows,
            'Fiorini_checks': hchecks,
            'timing': bars,
            'planning': timing.planning(design[-1], bars[-1]),
            'friction_bounds': compare.friction_bounds(h, bars, coeff, pipes),
            'Willert': w,
            'Willert_Superpipe': digitize.willert_superpipe(src / 'cic.pdf', s),
            'Bellani_settings': piv_settings,
            'Bellani_fig8_time': timing.piv_subset(),
            'Bellani_Fig6': c6,
            'Bellani_Fig7_candidates': d7,
            'Bellani_Fig8': c8,
            'Bellani_Fig10': digitize.bellani10(src / 'bellani.pdf'),
            'Bellani_HW_check': chk,
            'Bellani_crosses': crosses,
            'PIV_span': piv,
            'sensors': hot + sp + ld,
            'pairs': pair,
            'pair_tests': tests,
            'floors': floors,
            'facilities': compare.facilities(pipes, s, l, h, coeff),
            'gains': gain_sets,
            'common_gain': common,
            'ranking': bounds.ranking(h, s),
            'nearly_matched': nearly,
            'laws': law,
            'design': design,
        }
    )


def export(out, d):
    from locators import index

    out.mkdir(parents=True, exist_ok=True)
    (out / 'audit.json').write_text(
        json.dumps(d, indent=2, allow_nan=False) + '\n', encoding='utf-8'
    )
    for name, section in [
        ('hotwire', 'Fiorini'),
        ('nstap', 'Superpipe'),
        ('ldv', 'HiReff'),
        ('sensors', 'sensors'),
        ('pairs', 'pairs'),
    ]:
        dump_csv(out / (name + '.csv'), d[section])
    dump_csv(
        out / 'ldv_model.csv',
        [dict(panel_group=fig, **row) for fig in [3, 4] for row in d[f'Ono_Fig{fig}_LDV']],
    )
    # Keep figure-level and archive-level quantities distinct.
    dump_csv(
        out / 'piv.csv',
        [dict(year=2017, figure='7+5', **row) for row in d['Willert']]
        + [
            dict(year=2026, figure=str(fig), **row)
            for fig in [6, 8, 10]
            for row in d[f'Bellani_Fig{fig}']
        ],
    )
    dump_csv(
        out / 'gain_tests.csv',
        [
            dict(
                training=key[:2],
                re=row['re'],
                scope=row['scope'],
                n=row['n'],
                n_peak=row['n_peak'],
                row_lo=row['row_lo'],
                row_hi=row['row_hi'],
                x_lo=row['x_lo'],
                x_hi=row['x_hi'],
                g_min=row['g_min'],
                g_max=row['g_max'],
                lower=row['lower'],
                upper=row['upper'],
                model=model,
                template=(
                    ''
                    if model.endswith('_ideal')
                    else row['cutoff_source' if model.endswith('_cutoff') else 'grid_source']
                ),
                **row[model],
            )
            for key, group in d['gains'].items()
            for row in group
            for model in (
                'log_grid',
                'pow_grid',
                'log_ideal',
                'pow_ideal',
                'log_cutoff',
                'pow_cutoff',
            )
        ],
    )
    dump_csv(out / 'trace.csv', index(d))
    from figures import charts

    charts(out, d)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data', required=True, type=Path)
    ap.add_argument('--out', required=True, type=Path)
    args = ap.parse_args()
    if not __debug__:
        ap.error('Assertions are required. Do not pass -O.')
    if args.out.exists() and any(args.out.iterdir()):
        ap.error('Use an empty output directory so existing results cannot be overwritten.')
    dataset = build(args.data)
    export(args.out, dataset)
    print('OK. Wrote', args.out)
    print('B-G coefficients', dataset['coeff_BG'])
    for key, group in dataset['gains'].items():
        print(
            key,
            'log / power feasible counts out of 5',
            *[sum(row[k]['fits'] for row in group) for k in ('log_grid', 'pow_grid')],
        )
