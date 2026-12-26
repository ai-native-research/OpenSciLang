"""Independent scalar checks. With --dns only the Rome files are needed.
Python standard library. No generated files required. CC BY 4.0, dainuofei.
"""

import argparse
import json
from math import fsum, log, pi, sin
from pathlib import Path
from zipfile import ZipFile

from fetch import verify


def numbers(lines):
    return [
        [float(z) for z in ln.split()]
        for ln in lines
        if ln.strip() and not ln.lstrip().startswith((b'%', b'#'))
    ]


def vertex(three):
    # Divided differences on a nonuniform grid.
    (x, a), (y, b), (z, c) = three
    left = (b - a) / (y - x)
    right = (c - b) / (z - y)
    quad = (right - left) / (z - x)
    slope = left + quad * (y - x)
    assert quad < 0
    return y - slope / (2 * quad), b - slope**2 / (4 * quad)


def summary(data, ref):
    zone = [p for p in data if 5 <= p[0] <= 40]
    result = {'total': len(data), 'n': len(zone), 'status': 'empty'}
    if zone:
        p = max(zone, key=lambda t: t[1])
        j = zone.index(p)
        result.update(P=p[1], y=p[0], row1=data.index(p) + 1, status='edge')
        if 0 < j < len(zone) - 1:
            x, v = vertex(zone[j - 1 : j + 2])
            result.update(qy=x, qP=v, status='bracketed')
    if ref is not None:
        for k, v in result.items():
            if isinstance(v, float):
                assert abs(v - ref[k]) < 1e-8, (k, v, ref[k])
            else:
                assert v == ref[k], (k, v, ref[k])
    return result


def fit(x, y):
    a, b = fsum(x) / len(x), fsum(y) / len(y)
    m = fsum((q - a) * (r - b) for q, r in zip(x, y)) / fsum((q - a) ** 2 for q in x)
    return b - a * m, m


def archives(folder, d):
    rows = []
    with ZipFile(folder / 'spr.zip') as z:
        for i in range(1, 10):
            ref = d['Superpipe'][i - 1] if d else None
            stem = 'Smooth pipe data/'
            key = str(i) + '.txt'
            u = z.read(stem + 'Properties__Case' + key).decode().splitlines()
            prop = {s.split('[')[0].strip(): float(s.split()[-1]) for s in u if '[' in s}
            rat = prop['Friction velocity'] / prop['Kinematic viscosity']
            if d:
                assert abs(ref['re_uv'] - rat * prop['Pipe radius'] / 1000) < 1e-5
                assert abs(ref['L'] - rat * prop['Sensor length'] / 1e6) < 1e-7
            a = numbers(z.read(stem + 'Statistics_Case' + key).splitlines()[1:])
            rows.append(summary([(i[2], i[-1]) for i in a], ref))
    groups = {}
    with ZipFile(folder / 'hi.zip') as z:
        for year, mm in [(2022, 100), (2023, 100.78)]:
            stem = f'Streamwise component {year}/Ret'
            paths = sorted(
                (p for p in z.namelist() if p.startswith(stem) and p.endswith('.txt')),
                key=lambda p: int(p[len(stem) : -4]),
            )
            assert len(paths) == 9
            groups[year] = []
            for path in paths:
                ref = d['HiReff'][len(rows) - 9] if d else None
                f = z.read(path).splitlines()
                u, nu, r = map(float, f[1].split())
                if d:
                    assert ref['year'] == year and r == ref['re']
                    assert abs(ref['re_uv'] - mm * u / (2000 * nu)) < 1e-5
                data = [(a[0], a[-1]) for a in numbers(f[3:])]
                rows.append(summary(data, ref))
                groups[year].append({p for p in data if 5 <= p[0] <= 40})
    assert len(rows) == 27 and sum(row['total'] for row in rows) == 1144
    assert sum('qP' in p for p in rows) == 24
    assert [sum(map(len, v)) for v in groups.values()] == [85, 85]
    counts = [len(p & q) for p, q in zip(*groups.values())]
    assert sum(counts) == 59
    assert sum(p['P'] == q['P'] for p, q in zip(rows[9:18], rows[18:])) == 7
    if d:
        assert counts == [q['paired'] for q in d['version_matches']]
    print('Archives: 27 profiles, 1144 rows, 24 bracketed maxima.')
    print('Hi-Reff: 59 common pairs in two sets of 85. Seven matching peak heights.')


def dns(folder, d):
    # Use benchmark Re (not the rounded file names or viscous lengths).
    rt = [495.6, 1132.2, 1972.0, 3026.8, 6006.4, 12054.5]
    peaks, losses, errors, same_radius = [], [], [], []
    for j, n in enumerate((500, 1140, 2000, 3000, 6000, 12000)):
        row = d['DNS'][j] if d else None
        a = numbers((folder / f'Pipe_profiles_Retau{n}.dat').read_bytes().splitlines())
        peaks.append(summary([(i[0], i[3]) for i in a], row)['qP'])
        spectrum = numbers((folder / f'specth_Retau{n}_yp15.dat').read_bytes().splitlines())
        # Use each printed wavelength directly, then compare with the map
        # convention only when the large calculation is available.
        frac = 1 - 2 * pi * 15 / spectrum[0][0]
        loss = at_map = bound = 0.0
        for mode, f in enumerate(spectrum, 1):
            t = pi * 21 / (frac * f[0])
            loss += f[4] / mode * (1 - (sin(t) / t) ** 2)
            if d:
                u = 21 * mode / (2 * (row['r_spec'] - 15))
                at_map += f[4] / mode * (1 - (sin(u) / u) ** 2)
                # |d sinc²(t) / d ln t| <= 4.
                bound += 4 * f[4] / mode * abs(log(u / t))
        losses.append(loss)
        if d:
            assert abs(at_map - loss) <= bound + 1e-12
            same_radius.append(abs(at_map - row['d21']))
            errors.append(abs(loss - row['d21']))
    assert 0.9873 < min(losses) < 0.9874 and 1.0099 < max(losses) < 1.0101
    print('Six vertices. D(15,21) range:', min(losses), max(losses))
    if d:
        assert max(same_radius) < 1e-9
        print(f'Max loss differences: {max(errors):.3g}, using map radii {max(same_radius):.3g}.')
    gaps = []
    for n, key in [(4, 'BE'), (5, 'BF'), (6, 'BG')]:
        a, b = fit(list(map(log, rt[:n])), peaks[:n])
        c, e = fit([-(r ** (-0.25)) for r in rt[:n]], peaks[:n])
        if d:
            assert max(abs(i - j) for i, j in zip((a, b, c, e), d['coeff_' + key])) < 1e-8
        r = 22892
        gaps.append(abs(a + b * log(r) - c + e * r ** (-0.25)))
        print(
            key,
            'coefficients',
            *(round(k, 8) for k in (a, b, c, e)),
            'gap(22892)',
            round(gaps[-1], 6),
        )
    assert gaps[2] < gaps[1] < 0.532 < gaps[0]
    if d:
        # Only arithmetic here. PDF coordinates are re-read by analyse.py.
        obs = {p['re']: p['raw_P'] for p in d['Fiorini']}
        tmp = {
            q['re']: q['wire_P'] - q['reference_P3']
            for q in d['sensors']
            if q['device'] == 'CIC-HW'
        }
        assert len(d['pairs']) == 6
        for q in d['pairs']:
            i, j = q['short'], q['long']
            k = tmp[i] - obs[i] - tmp[j] + obs[j]
            assert abs(k + b * log(i / j) - q['excess_log']) < 1e-8
            assert abs(k + e * (j ** (-0.25) - i ** (-0.25)) - q['excess_pow']) < 1e-8
        print('Six pair differences checked against local output.')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data', required=True, type=Path)
    ap.add_argument('--dns', action='store_true', help='only the 12 small Rome files')
    ap.add_argument('--audit', type=Path, help='also compare with a locally generated audit.json')
    args = ap.parse_args()
    if not __debug__:
        ap.error('Do not disable assertions.')
    verify(args.data, subset='dns' if args.dns else 'small')
    saved = json.loads(args.audit.read_text(encoding='utf-8')) if args.audit else None
    if not args.dns:
        archives(args.data, saved)
    dns(args.data, saved)
