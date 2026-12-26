import json, sys, itertools
from mpmath import iv, mp
iv.dps = 50
V = json.load(open(sys.argv[1]))
print('n vectors', len(V), 'distinct directions:', len({tuple(x) for x in V}) == len(V))
def cosb(deg):  # interval for cos(deg degrees)
    return iv.cos(iv.pi * deg / 180)
for lo, hi, flo in [(57, 63, 96), (57.4, 62.6, 96.4), (57.5, 62.5, 96.5)]:
    c_hi, c_lo, c_f = cosb(mp.mpf(lo)), cosb(mp.mpf(hi)), cosb(mp.mpf(flo))
    bad = 0; undecided = 0
    for u, v in itertools.combinations(V, 2):
        d = sum(a*b for a, b in zip(u, v)); uu = sum(a*a for a in u); vv = sum(a*a for a in v)
        c = iv.mpf(d) / iv.sqrt(iv.mpf(uu) * vv)
        near = (c >= c_lo) is True and (c <= c_hi) is True   # mpmath iv comparisons: True only if certain
        far = (c <= c_f) is True
        if near or far: continue
        # check certainty of failure
        nearpos = not ((c < c_lo) is True or (c > c_hi) is True)
        farpos = not ((c > c_f) is True)
        if nearpos or farpos: undecided += 1
        else: bad += 1
    print('window [%g,%g] U [%g,180]: pairs certainly failing %d, undecided %d' % (lo, hi, flo, bad, undecided))
