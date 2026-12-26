"""Pull (MC - quadrature)/SE for every line of mc.out, per mode.  Usage: python compare.py mc.out"""
import re, sys
import mpmath as mp
import tcut
mp.mp.dps = 25
mode = None
for line in open(sys.argv[1]):
    if line.startswith('mode'):
        mode = line.split()[1]; worst = 0; print(line.strip()); continue
    m = re.search(r'gamma\s+(\S+) x (\S+) thr (\S+)\s+T=(\S+) \+- (\S+)', line)
    if m:
        g, x, thr, T, se = map(float, m.groups())
        q = float(tcut.T(mp.mpf(x), mp.mpf(thr) ** 2, mp.mpf(g)))
        print('  gamma %5.2f x %.6f thr %.1f  quad %.6f  MC %.6f  pull %+.2f' % (g, x, thr, q, T, (T - q) / se))
