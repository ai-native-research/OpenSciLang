"""Make a private index of symbols in reader-supplied PDFs. CC BY 4.0.
X,Z are the native rightward/downward PDF or image coordinates.
The calibration tuple is documented for each figure in README.md.
"""

from laufer import FRAMES


def index(d):
    rows = []

    def add(src, page, panel, frame, shape, xy, axis, method, key, warning=''):
        rows.append(
            {
                'input': src,
                'pdf_page': page,
                'panel': panel,
                'units_or_frame': frame,
                'symbol': shape,
                'X': xy[0],
                'Z': xy[1],
                'axis': axis,
                'method': method,
                'note': warning,
                'audit_key': key,
            }
        )

    for i, (row, test) in enumerate(zip(d['Fiorini'], d['Fiorini_checks'])):
        for j, step in enumerate(['raw', 'corr']):
            if row['probe'] == 3:
                page, panel = 88 + j, '4.' + str(7 + j)
            else:
                panel = row['fig']
                page = 101 if panel in ('4.20', '4.21') else 102
            z = test[step + '_locator']
            symbol = {1: 'circle', 2: 'cross', 3: 'diamond', 4: 'square'}[row['probe']]
            add(
                'fior.pdf',
                page,
                panel,
                'pt',
                symbol if step == 'raw' or row['probe'] == 3 else 'path vertex',
                (z['x'], z['z']),
                z['axis'],
                'window maximum',
                f'Fiorini[{i}].{step}_P',
                'registration offset' if row['probe'] == 1 else '',
            )

    shapes = ['triangle', 'square', 'diamond']
    for fig, page, size in [(3, 8, '1753x1669'), (4, 9, '1753x1908')]:
        group = f'Ono_Fig{fig}_LDV'
        for i, r in enumerate(d[group]):
            for j, stage in enumerate(['raw', 'corr']):
                point = r[stage + '_mark']
                panels = (
                    '3b' + ('c' if r.get('boundary') == 'exp(-2)' else 'd')
                    if fig == 3
                    else r['figure']
                )
                label = ('filled ' if not j else 'open ') + shapes[r['case'] - 1]
                add(
                    'ono.pdf',
                    page,
                    panels[0] + panels[j + 1],
                    size,
                    label,
                    (point['x'], point['z']),
                    r[stage + '_axis'],
                    'legend template',
                    f'{group}[{i}].P{stage}',
                    (
                        'near tie or overlap'
                        if len(point['near']) > 1
                        else 'visible candidates only'
                    ),
                )

    for i, r in enumerate(d['Ono_Fig8_high']):
        key = f'Ono_Fig8_high[{i}]'
        add(
            'ono.pdf',
            11,
            '8a',
            '1753x770',
            shapes[r['case'] - 1],
            r['pixel'],
            [257, 279, 665.5, 59.5],
            'legend template',
            key + '.Praw',
        )
        if 'corr_pixel' in r:
            first = r['case'] == 1
            add(
                'ono.pdf',
                11,
                '8a',
                '1753x770',
                'average' if first else 'half-filled',
                r['corr_pixel'],
                [257, 279, 665.5, 59.5],
                'disk' if first else 'local template',
                key + '.Pcorr',
                'overlap',
            )
    for i, r in enumerate(d['Ono_Fig9']):
        for j, point in enumerate(r['rank_pixel']):
            add(
                'ono.pdf',
                11,
                '8b',
                '1753x770',
                shapes[j],
                point,
                [1024.5, 348.6, 369, 2980],
                'sort by size',
                f'Ono_Fig9[{i}].deviation[{j}]',
                'provisional pairing',
            )
    for src, page, fig, size, axis, name in [
        ('ono.pdf', 12, '9', '927x717', [275, 309, 601, 584.5 / 6], 'Ono_Fig9'),
        ('ono.pdf', 12, '10', '1353x680', [78.6, 212.2, 14.5, 129], 'Ono_Fig10'),
        ('ono23.pdf', 8, '3a', '2272x984', [269.5, 308.5, 74, 186], 'Ono23_Fig3'),
    ]:
        for i, r in enumerate(d[name]):
            x, upper, lower = r['cap_pixel']
            for end, z in [('top', upper), ('bottom', lower)]:
                hand = r['method'].startswith(end)
                add(
                    src,
                    page,
                    fig,
                    size,
                    end + ' cap',
                    (x, z),
                    axis,
                    'manual tip' if hand else 'column and row width',
                    f'{name}[{i}].bar',
                    'occluded, X is shaft centre' if hand else '',
                )

    for k, kind in [('Bellani_Fig7_candidates', 'red disk'), ('Bellani_crosses', 'cross')]:
        for j, p in enumerate(d[k]):
            add(
                'bellani.pdf',
                10,
                '7',
                '1084x913',
                kind,
                (p['x'], p['z']),
                [141, 980, 812, 68],
                'distance transform' if 'cut' in p else 'X template',
                f'{k}[{j}]',
                'possible overlap',
            )
    for i, r in enumerate(d['NBS']['cases']):
        for name, frame in FRAMES.items():
            later = name == 'reprint'
            source = 'laufer.pdf' if later else 'laufer53.pdf'
            for j, xy in enumerate(r['detection'][name]['pixel_centres']):
                add(
                    source,
                    frame[0],
                    {'pressure': 2, 'ratio': 6, 'inner': 25, 'reprint': 25}[name],
                    '300 dpi',
                    'circle' if not i else ('square' if later else 'dot'),
                    xy,
                    frame[1:],
                    'local grid lines',
                    f'NBS.cases[{i}].detection.{name}.pixel_centres[{j}]',
                    'grid may cross symbol',
                )
    return rows
