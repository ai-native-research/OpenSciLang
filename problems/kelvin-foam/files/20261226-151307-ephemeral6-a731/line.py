# independent check of f(S) < q (S - zb) on [s0, T] using monotone bounds per sub-interval (no interval library)
import mpmath as mp
mp.mp.dps = 50
s0 = mp.cbrt(36*mp.pi); b = s0*24/25; k = mp.pi/24
u = lambda S: (S/b)**mp.mpf(1.5)
f = lambda S: S**2*(1 - k/(u(S)-1))
zb, q = mp.mpf('5.0393'), mp.mpf('65.3')
for n in [271, 272]:
    T = n*zb - (n-1)*s0
    # sub-intervals: geometric refinement; bound sup f on [lo,hi] by hi^2 - k*lo^2/(u(hi)-1), inf line by q(lo-zb)
    def ok(lo, hi, dep=0):
        if hi**2 - k*lo**2/(u(hi)-1) < q*(lo-zb): return 1
        if dep > 60: return None
        m = (lo+hi)/2; a = ok(lo, m, dep+1); 
        if a is None: return None
        c = ok(m, hi, dep+1); return None if c is None else a+c
    N = 400; tot = 0; fail = None
    for i in range(N):
        lo = s0 + (T-s0)*i/N; hi = s0 + (T-s0)*(i+1)/N
        r = ok(lo, hi)
        if r is None: fail = (lo, hi); break
        tot += r
    print('n', n, 'T', mp.nstr(T, 10), 'boxes', tot, 'fail at', fail and mp.nstr(fail[0], 8))
print('f(zb)', f(zb), 'z', b*(1+k)**(mp.mpf(2)/3))
