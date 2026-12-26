"""Grid check (not a proof): number of direction changes of T_d(x) on (0, 2-d), and the
largest ratio T(x2)/T(x1) over grid pairs x1 < x2 (ordered point bins), full thermal.
Usage: python unimodal.py
"""
import mpmath as mp
import tcut
from multiprocessing import Pool


def Tx(a):
    x, d, g = a
    mp.mp.dps = 25
    return float(tcut.T(mp.mpf(x), mp.mpf(d), mp.mpf(g)))


if __name__ == '__main__':
    for thr, gam in [('1', '-0.5'), ('1', '-1'), ('1.2', '-0.5'), ('1.2', '-1')]:
        d = float(mp.mpf(thr) ** 2)
        top = 2 - d
        # dense near 0, then uniform
        xs = [0.0] + [top * (k / 400) ** 2 for k in range(1, 400)]
        with Pool(16) as p:
            T = p.map(Tx, [(x, d, gam) for x in xs])
        diffs = [b - a for a, b in zip(T, T[1:])]
        sgn = [1 if v > 0 else -1 for v in diffs if v != 0]
        changes = sum(1 for a, b in zip(sgn, sgn[1:]) if a != b)
        best, run_min = 0.0, T[0]
        for t in T[1:]:
            if run_min > 0:
                best = max(best, t / run_min - 1)
            run_min = min(run_min, t) if run_min > 0 else t
        print('thr', thr, 'gamma', gam, 'grid', len(xs), 'direction changes', changes,
              'max ordered ratio-1 %.6g' % best, 'T(last)=%.3g' % T[-1])
