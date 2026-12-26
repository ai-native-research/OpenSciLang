"""Compare Bauder Table A.1 (cm ice) with GLAMOS Unteraar annual point mass balance.

Usage: python -I compare.py a1.csv DIR_r2021 DIR_r2024 DIR_r2026 [more release dirs]
Each release dir must contain annual/unteraar_annual.dat (and the other glaciers for the control).
"""
import sys, csv, os, glob, math
from statistics import mean, median

a1 = {}
for r in csv.DictReader(open(sys.argv[1], encoding='utf-8')):
    d0, m0 = map(int, r['d0'].split('/'))
    d1, m1 = map(int, r['d1'].split('/'))
    a1[(r['stake'], int(r['endyear']))] = dict(b=int(r['b_cm_ice']), u=int(r['u_cm']),
                                              md0=(m0, d0), md1=(m1, d1))


def read_dat(path):
    out = []
    for line in open(path, encoding='latin-1'):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        out.append(dict(name=f[0], date0=f[1], date1=f[3], period=float(f[5]), dq=int(f[6]),
                        R=int(float(f[11])), rho=int(float(f[12])), rq=int(f[13]),
                        W=int(float(f[14])), mq=int(f[15]), mt=int(f[16]),
                        E=int(float(f[17])), Er=int(float(f[18])), Ed=int(float(f[19]))))
    return out


def trunc(x):
    return int(x) if x >= 0 else -int(-x)


for rel in sys.argv[2:]:
    tag = os.path.basename(rel.rstrip('/\\'))
    rows = read_dat(os.path.join(rel, 'annual', 'unteraar_annual.dat'))
    keyed, md_ok = [], []
    unmatched = []
    for r in rows:
        k = (r['name'], int(r['date1'][:4]))
        if k not in a1:
            unmatched.append(k)
            continue
        t = a1[k]
        keyed.append((r, t))
        md0 = (int(r['date0'][4:6]), int(r['date0'][6:8]))
        md1 = (int(r['date1'][4:6]), int(r['date1'][6:8]))
        if md0 == t['md0'] and md1 == t['md1']:
            md_ok.append((r, t))
    W = [r['W'] for r, t in md_ok]
    B9 = [9 * t['b'] for r, t in md_ok]
    B10 = [10 * t['b'] for r, t in md_ok]
    n = len(md_ok)
    print(f'== {tag}: rows {len(rows)}, keys matched {len(keyed)}, unmatched {len(unmatched)}, '
          f'month-day matched {n}')
    print(f'   mean W {mean(W):.2f}  mean 9B {mean(B9):.2f}  diff {mean(W)-mean(B9):.2f}  '
          f'ratio {mean(W)/mean(B9):.4f}  mean 10B {mean(B10):.2f}')
    eq9 = sum(1 for w, b in zip(W, B9) if abs(w - b) <= 1)
    eq10 = sum(1 for w, b in zip(W, B10) if w == b)
    eq10p1 = sum(1 for w, b in zip(W, B10) if w == b + 1)
    d = [w - b for w, b in zip(W, B9)]
    print(f'   |W-9B|<=1: {eq9}/{n};  W==10B: {eq10};  W==10B+1: {eq10p1};  '
          f'W-9B range {min(d)}..{max(d)}, median {median(d)}')
    # within table uncertainty: |W-9B| <= 9u+1
    tol = sum(1 for (r, t) in md_ok if abs(r['W'] - 9 * t['b']) <= 9 * t['u'] + 1)
    print(f'   within 9u+1 of 9B: {tol}/{n}')
    # rho and flags of matched rows
    print('   rho set', sorted({r['rho'] for r, t in keyed}), 'rq set', sorted({r['rq'] for r, t in keyed}))
    # R relation: R vs B (cm) for all keyed rows
    rB = sum(1 for r, t in keyed if r['R'] == t['b'])
    rH = sum(1 for r, t in keyed if r['R'] == trunc(100 * t['b'] / 9))
    rH10 = sum(1 for r, t in keyed if r['R'] == trunc(trunc(100 * t['b'] / 9) / 10))
    print(f'   R==B {rB}, R==T(100B/9) {rH}, R==T(T(100B/9)/10) {rH10}  (of {len(keyed)})')
    # stake 100, 1998
    for r, t in keyed:
        if r['name'] == '100' and r['date1'].startswith('1998'):
            print(f"   stake 100 1997-98: R {r['R']} W {r['W']} E {r['E']} Ed {r['Ed']}  table b {t['b']}+-{t['u']}"
                  f"  9B {9*t['b']}")
    # month-day mismatches
    mm = [(r['name'], r['date0'], r['date1'], t['md0'], t['md1']) for r, t in keyed if (r, t) not in md_ok]
    print(f'   md mismatches {len(mm)}; first: {mm[:2]}')
    # Control: other glaciers, ice rows ending 1997-1999, rho=900, quality 1: W vs 9R
    worst, nctl, nglac = 0, 0, set()
    for p in glob.glob(os.path.join(rel, 'annual', '*_annual.dat')):
        g = os.path.basename(p).replace('_annual.dat', '')
        if g == 'unteraar':
            continue
        try:
            rr = read_dat(p)
        except ValueError as e:
            print(f'   control: skipped {g} ({e})')
            continue
        for r in rr:
            if r['date1'][:4] in ('1997', '1998', '1999') and r['rho'] == 900 and r['W'] < 0 \
                    and r['rq'] == 1:
                nctl += 1
                nglac.add(g)
                worst = max(worst, abs(r['W'] - 9 * r['R']))
    print(f'   control (other glaciers, rho=900, 1997-99, W<0): {nctl} rows, {len(nglac)} glaciers, '
          f'max |W-9R| = {worst} mm')
    uw = [r for r, t in keyed]
    print(f'   unteraar keyed rows max |W-9R| = {max(abs(r["W"]-9*r["R"]) for r in uw)} mm')
