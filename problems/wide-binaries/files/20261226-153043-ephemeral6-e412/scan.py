"""Spot-check (not a proof) of the claim that the maximal relative rise does not grow
when the threshold rises above 1 or gamma decreases (full thermal).  Also a precision check.
Usage: python scan.py
"""
import mpmath as mp
import tcut
from multiprocessing import Pool


def job(a):
    thr, gam = a
    mp.mp.dps = 30
    d = mp.mpf(thr) ** 2
    g = mp.mpf(gam)
    T0 = tcut.T(mp.mpf(0), d, g)
    xp, Tp = tcut.peak(d, g, mp.mpf('0.2'))
    return thr, gam, mp.nstr(xp, 6), mp.nstr(Tp / T0 - 1, 6)


if __name__ == '__main__':
    # precision: same point at two working precisions
    for dps in (25, 50):
        mp.mp.dps = dps
        print('dps', dps, 'T(x=0.0290179, thr 1, gamma -1) =',
              mp.nstr(tcut.T(mp.mpf('0.0290179'), mp.mpf(1), mp.mpf(-1)), 22))
    jobs = [(t, '-0.5') for t in ['1', '1.05', '1.1', '1.15', '1.2', '1.3', '1.4']] + \
           [('1', g) for g in ['-0.5', '-0.6', '-0.75', '-0.9', '-1.25']]
    with Pool(12) as p:
        for r in p.map(job, jobs):
            print('thr', r[0], 'gamma', r[1], 'x_peak', r[2], 'rel_rise', r[3])
