"""Published-data adapters; factual lookup values are keyed to the sources
listed in README.md. CC BY 4.0, dainuofei.
"""

import io
import re
import unicodedata
import zipfile
from decimal import Decimal
from fractions import Fraction

import digitize
import numpy as np
import pymupdf as pdf
from physics import peak, summary


def superpipe(src):
    # No JFM or PRL table is needed for this reconstruction.
    # Retain the comparison with their printed conditions in the text.
    prof, rows = [], []
    with zipfile.ZipFile(src / 'spr.zip') as f:
        for i in range(1, 10):
            p = f.read(f'Smooth pipe data/Properties__Case{i}.txt').decode().splitlines()
            assert 'Spatial filtering correction applied to variances' in p[-1]
            r, u, nu, Rmm, ell = [float(p[k].split()[-1]) for k in (2, 4, 5, 6, 7)]
            R = Rmm * 1e-3
            b = f.read(f'Smooth pipe data/Statistics_Case{i}.txt')
            assert b.splitlines()[0].split()[-1] == b'u2_plus'
            idx, m, x, _mean, v = np.loadtxt(io.BytesIO(b), skiprows=1).T
            assert np.all(idx == np.arange(1, len(x) + 1))
            Y = x * R / m
            assert max(abs(Y / r - 1)) < 0.0002
            L = ell * 1e-6 * u / nu
            pk = summary(x, v)
            # Effect of an additive wall-position shift only. Does not undo
            # the authors' correction. Keep maxima at the window edge flagged.
            for sign, name in [(-1, 'minus5um_'), (1, 'plus5um_')]:
                p = peak(x + sign * 5e-6 * u / nu, v)
                pk.update({name + k: p.get(k) for k in ('n', 'status', 'P', 'y')})
            rows.append(
                dict(
                    case=i,
                    re=int(r),
                    re_uv=u * R / nu,
                    re_y=np.median(Y),
                    max_pct=max(abs(Y / r - 1)) * 100,
                    L=L,
                    um=ell,
                    krms_plus=0.15e-6 * u / nu,
                    input_file=f'Statistics_Case{i}.txt',
                    file_line=1 + pk['row1'] if 'row1' in pk else None,
                    errV=pk.get('P', 0) * 0.034 if 'P' in pk else None,
                    zero5um=5e-6 * u / nu,
                    **pk,
                )
            )
            prof.append({'case': i, 're': int(r), 'y': x, 'v': v, 'L': L})
    return prof, rows


def last_digit(header):
    """If every printed field is rounded at its last digit, enclose D in mm."""

    def bracket(text):
        value = Decimal(text.decode('ascii'))
        half = Fraction(10) ** value.as_tuple().exponent / 2
        return Fraction(value) - half, Fraction(value) + half

    (u, U), (n, N), (r, R) = map(bracket, header)
    return float(2000 * r * n / U), float(2000 * R * N / u)


def hireff(src):
    # Ono et al., PoF 2022 p.2 (nominal glass ID 100 mm) and JFM 2023
    # manuscript, line 117 (100.78 mm); do not silently impute a common ID.
    with pdf.open(src / 'ono23.pdf') as doc:
        excerpt = (
            doc[4]
            .get_text()
            .split('nominal Reynolds numbers were set to')[1]
            .split('The deviations')[0]
        )
    # Exclude line numbers in the margin of this PDF.
    nominal = [int(s) for s in re.findall(r'\b\d{3,5}\b', excerpt) if int(s) > 500]
    assert len(nominal) == 9
    prof, rows = {}, []
    with zipfile.ZipFile(src / 'hi.zip') as f:
        for yr, R in [(2022, 0.050), (2023, 0.05039)]:
            prof[yr] = []
            for tag in (
                1000,
                2000,
                3000,
                4000,
                6000,
                8600 if yr == 2022 else 8800,
                11000,
                14000,
                20000,
            ):
                b = f.read(f'Streamwise component {yr}/Ret{tag}.txt')
                fields = b.splitlines()[1].split()
                u, nu, r = map(float, fields)
                dlo, dhi = last_digit(fields)
                assert b.splitlines()[2].split()[-1] == b"u'+^2"
                a = np.loadtxt(io.BytesIO(b), skiprows=3)
                x, z, v = a[:, 0], a[:, 1], a[:, -1]
                assert len(x) > 20 and np.min(z) > 0
                Y = x / z
                m = np.argmax(np.abs(Y / r - 1))
                within = (x >= 5) & (x <= 40)
                recalc = peak(z * r, v)
                pk = summary(x, v)
                nom = nominal[len(prof[yr])] if yr == 2023 else None
                speed = None
                if yr == 2022:
                    assert b.splitlines()[2].split()[2] == b'U+'
                    speed = u * a[pk['row1'] - 1, 2]
                rows.append(
                    dict(
                        year=yr,
                        tag=tag,
                        re=int(r),
                        input_file=f'Streamwise component {yr}/Ret{tag}.txt',
                        file_line=3 + pk['row1'],
                        U_peak_m_s=speed,
                        below_test_speed=None if speed is None else speed < 1.3,
                        nominal=nom,
                        nominal_pct=100 * (r / nom - 1) if nom else None,
                        D_mm=2000 * r * nu / u,
                        D_lo=dlo,
                        D_hi=dhi,
                        re_uv=u * R / nu,
                        uv_pct=(u * R / nu / r - 1) * 100,
                        re_y=np.median(Y),
                        max_pct=max(abs(Y / r - 1)) * 100,
                        worst_row=m + 1,
                        within_pct=max(abs(Y[within] / r - 1)) * 100,
                        over_0p1pct=int(np.sum(abs(Y / r - 1) > 0.001)),
                        worst_y=x[m],
                        projected_y=recalc['y'],
                        projected_P=recalc['P'],
                        **pk,
                    )
                )
                prof[yr].append({'year': yr, 'tag': tag, 're': int(r), 'y': x, 'v': v})
    matches = []
    for a, b in zip(prof[2022], prof[2023]):

        def subset(p, xy):
            t = (p['y'] >= 5) & (p['y'] <= 40)
            return set(zip(p['y'][t], p['v'][t])) if xy else set(p['v'][t])

        i, j = [peak(p['y'], p['v']) for p in (a, b)]
        matches.append(
            {
                're22': a['re'],
                're23': b['re'],
                'paired': len(subset(a, True) & subset(b, True)),
                'sameV': len(subset(a, False) & subset(b, False)),
                'dP': j['P'] - i['P'],
                'dy': j['y'] - i['y'],
                'dqP': j['qP'] - i['qP'],
            }
        )
    return prof, rows, matches


def wire_specs(path):
    """Read Table 2.2 in the pinned thesis. Skip cross-wires and pair each
    single wire with the nearest 250 µm run in Re (also check the panel)."""
    with pdf.open(path) as doc:
        text = doc[63].get_text()
    tokens = text.split('symbol\n', 1)[1].split('5 (U-V)', 1)[0].split()
    assert len(tokens) == 11 * 13
    data = []
    for k in range(0, len(tokens), 13):
        i, um, _, _, ucl, _, r, star, l, timer, turns, _, sym = tokens[k : k + 13]
        assert sym in ('♦', '×', '⃝', '□')
        data.append(
            {
                're': int(r),
                'probe': int(i),
                'um': int(um),
                'star': float(star),
                'printed': float(l),
                'T': int(timer),
                'turns': int(turns),
                'Ucl': float(ucl),
            }
        )
    short = [a['re'] for a in data if a['probe'] == 3]
    for a in data:
        a['ref'] = min(short, key=lambda r: abs(r - a['re']))
    return sorted(data, key=lambda a: (a['ref'], -int(a['probe'] == 3), a['um']))


# Approximate L+ printed in the Figs. 4.20–23 legends, in probe order.
# They need not equal the lengths calculated from Table 2.2.
LEGEND_L = {
    6699: 3.6,
    6510: 7.0,
    14768: 8.0,
    14458: 16.0,
    14369: 33.0,
    22892: 12.0,
    22220: 50.0,
    23049: 55.0,
    30969: 18.0,
    31086: 78.0,
}


def smits_thesis(x, v, L, wrong=False, at15=None, printed=False):
    """Fiorini (4.2–3), E negative. Use Smits et al. (2011) (3.11) for
    the shape. The literal superscript +1 in (4.4) is a separate test."""
    if at15 is None:
        assert x[0] < 15 < x[-1]
        at15 = np.interp(15, x, v)
    E = 0.0126 if wrong else -0.0126
    M = 6.13 * np.tanh(0.056 * L) * np.tanh(0.0086 * L - E) / at15
    shape = (15 + np.log(2)) / (16 if printed else np.logaddexp(15, x))
    return v * (1 + shape * M)


def hotwire(src):
    short = {r["re"]: r for r in digitize.fiorini(src / 'fior.pdf')}
    other = {r["re"]: r for r in digitize.fiorini_other(src / 'fior.pdf')}
    specs = wire_specs(src / 'fior.pdf')
    assert set(short) | set(other) == {q['re'] for q in specs}
    result, rows, checks = [], [], []
    for spec in specs:
        r, probe, ell, star, L0, pair = (
            spec[k] for k in ('re', 'probe', 'um', 'star', 'printed', 'ref')
        )
        if probe != 3:
            assert other[r]['fig'] == other[pair]['fig']
        L = ell * r / 450000
        a = short[r] if probe == 3 else other[r]
        b = other.get(r)
        x, v, y, w = a['y'], a['v'], a['yc'], a['vc']
        assert len(x) == len(y) and np.max(np.abs(np.log(x / y))) < 0.009
        pre, post = peak(x, v), peak(y, w)
        assert 'idx' in pre and 'idx' in post
        j = pre['idx']
        rec = {
            're': r,
            'ref': pair,
            'probe': probe,
            'um': ell,
            'L': L,
            're_star': 450000 / star,
            'table_L': L0,
            'fig': '4.7+8' if probe == 3 else '4.' + str(b['fig']),
        }
        rec['legend_L'] = LEGEND_L.get(r)
        s = summary(x, v)
        rec.update({'raw_' + k: g for k, g in s.items()})
        rec.update({'corr_' + k: g for k, g in summary(y, w).items()})
        rec['dP'] = post['P'] - pre['P']
        if probe == 3:
            rec.update(errlo=a['errlo'][j], errhi=a['errhi'][j])
            t = (x >= 5) & (x <= 40)
            rec['envelope_lo'] = max((a['va'] - a['errlo'])[t])
            rec['envelope_hi'] = max((a['va'] + a['errhi'])[t])
        rows.append(rec)
        # Evaluate formula at *paired abscissae*. The offset in circle
        # centres affects y and inferred V(15), not the two measured heights.
        mask = (x >= 5) & (x <= 40)
        good = smits_thesis(y, v, L)
        bad = smits_thesis(y, v, L, wrong=True)
        by_peak = smits_thesis(y, v, L, at15=pre["P"])
        diag = {
            're': r,
            'd49_Re': a['fig49re'] - r,
            'd49_P': a['fig49p'] - post['P'],
            'dx_log': max(abs(np.log(x / y))),
            'max_err': max(abs((good - w)[mask])),
            'max_err_wrong': max(abs((bad - w)[mask])),
            'max_err_print': max(abs((smits_thesis(y, v, L, printed=True) - w)[mask])),
            'max_err_rawx': max(abs((smits_thesis(x, v, L) - w)[mask])),
            'max_err_rawx_vmax': max(abs((smits_thesis(x, v, L, at15=pre['P']) - w)[mask])),
            'n_raw': int(sum(mask)),
            'n_corr': int(sum((y >= 5) & (y <= 40))),
            'mismatched_mask': int(sum(mask != ((y >= 5) & (y <= 40)))),
            'peak_err': peak(y, good)['P'] - post['P'],
            'peak_err_tab': peak(y, smits_thesis(y, v, L0))['P'] - post['P'],
            'max_err_vmax': max(abs((by_peak - w)[mask])),
            'peak_err_vmax': peak(y, by_peak)['P'] - post['P'],
        }
        for step, pick in [('raw', pre), ('corr', post)]:
            left, unit, top, bottom = a[step + '_axis']
            diag[step + '_locator'] = {
                'axis': [left, unit, top, bottom],
                'x': left + unit * np.log10(pick['y']),
                'z': bottom - (bottom - top) * (pick['P'] - 2) / 9,
            }
        if r in LEGEND_L:
            theo = smits_thesis(y, v, LEGEND_L[r])
            diag['max_err_legend'] = max(abs((theo - w)[mask]))
        if probe == 3:
            diag.update(dA_logy=max(abs(np.log(x / a["ya"]))), dA_V=max(abs(v - a['va'])))
            if b:
                diag.update(other_raw=max(abs(v - b['v'])), other_corr=max(abs(w - b['vc'])))
        if b:
            diag['pair_offset_pt'] = b['dx']
        checks.append(diag)
        if probe == 1:
            # Trial displacement from independent legend geometry. No change
            # to the values retained from plot paths.
            vv = v - 0.17 * 9 / b['panel_height_pt']
            displaced = smits_thesis(y, vv, L, at15=peak(x, vv)['P'])
            diag['circle_down_017pt_max_err_vmax'] = max(abs((displaced - w)[mask]))
        result.append(dict(**a, L=L, probe=probe, ref=pair, legend_L=LEGEND_L.get(r), spec=spec))
    assert sum(len(a["y"]) for a in result) == 483
    return result, rows, checks


def piv_specs(src):
    """Willert 2017 Table 1 and Bellani 2026 PDF pp. 5–6.
    Rows of the named tables are columns in the local output."""

    def text(file, page):
        with pdf.open(src / file) as doc:
            return unicodedata.normalize('NFKC', doc[page - 1].get_text())

    def read(t, name, n, thousands=False, percent=False):
        tokens = t.split(name + '\n', 1)[1].split()
        if thousands:
            vals = [int(a + b) for a, b in zip(tokens[: 2 * n : 2], tokens[1 : 2 * n : 2])]
        else:
            assert all(u.endswith('%') == percent for u in tokens[:n])
            vals = [float(u.rstrip('%')) for u in tokens[:n]]
        assert len(vals) == n
        return vals

    w = text('cic.pdf', 5).split('Bulk velocity', 1)[1]
    runs = read(w, 'Reτ', 5, True)
    cols = [read(w, k, 5) for k in ('ν/uτ', 'IWx+', 'IWy+', 'IWz+')]
    flt = [-v for v in read(w, 'at y+ = 15', 5, percent=True)]
    assert min(flt) > 0
    noise = read(w.split('Noise estimate', 1)[1].split('= 15\n', 1)[1], 'εnu′u′', 5, percent=True)
    eps = read(w, 'εu′', 5, percent=True)
    n = read(w, 'Neff', 5, True)
    b, c = text('bellani.pdf', 5), text('bellani.pdf', 6)
    tags = read(c, 'Reτ', 6, True)
    assert tags == read(b, 'Reτ', 6, True)
    sizes = [read(c, k, 6) for k in ('IWx+', 'IWy+', 'IWz+')]
    return (
        list(zip(runs, *cols, flt, noise, n, eps)),
        list(zip(tags, read(b, 'ν/uτ', 6), *sizes, read(c, 'Neff', 6, True))),
    )


def piv(src, hot):
    p = digitize.willert(src / 'cic.pdf')
    w = []
    w17, b26 = piv_specs(src)
    for a, (r, star, X, Y, Z, flt, noise, neff, eps) in zip(p, w17):
        w.append(
            dict(
                **a,
                table_re=r,
                re_star=450000 / star,
                X=X,
                Y=Y,
                Z=Z,
                filter_loss_pct=flt,
                noise_pct=noise,
                y_mm=a['y'] * 450 / a['re'],
                effective_N=neff,
                rms_pct_above1mm=eps,
                scenario15=a['curve15'] / (1 - (flt - noise) * 0.01),
            )
        )
    b, dots, window, reuse, crosses = digitize.bellani(src / 'bellani.pdf', hot[-1])
    param = [
        {'table_re': r, 're_star': 450000 / star, 'X': x, 'Y': y, 'Z': z, 'effective_N': neff}
        for r, star, x, y, z, neff in b26
    ]
    return w, param, b, dots, window, [dict(test=k, **a) for k, a in reuse.items()], crosses


def cosma(src):
    """Richter et al. 2021, Table 1. Physical length implied by L+ times
    printed viscous length. Compare nominal R=30 mm to both printed scales."""
    with pdf.open(src / 'cosma.pdf') as doc:
        text = doc[1].get_text()
    cells = text.split('Table 1: Examined', 1)[1].rsplit('[-]', 1)[1].split('ℓc =', 1)[0].split()
    assert len(cells) == 40
    pars = [
        (int(cells[i + 4]), float(cells[i + 5]), float(cells[i + 6]), int(cells[i + 7]))
        for i in range(0, len(cells), 8)
    ]
    rows = []
    for (r, star, L, y0), (x, v) in zip(pars, digitize.cosma(src / 'cosma.pdf')):
        t = peak(x, v)
        inside = (x >= 5) & (x <= 40)
        z = {
            're': r,
            're_star': 30000 / star,
            'L': L,
            'implied_um': star * L,
            'y0_table': y0,
            'y0_marker': x[0],
            'n': t['n'],
            'status': t['status'],
            'y': t.get('y'),
            'P': t.get('P'),
        }
        if t['status'] == 'bracketed':
            # 1 px per candidate vertically (10/192). Allow both maxima to move.
            near = x[inside & (v >= t['P'] - 20 / 192)]
            z.update(y_lo=near.min(), y_hi=near.max())
        rows.append(z)
    return rows
