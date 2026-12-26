#!/usr/bin/env python3
"""Reduce the case-G cross-section (r-theta plane, one snapshot) to, for every
radial cell j: ring mean of U, ring variance of U, and the low azimuthal Fourier
modes (n = 0..NMAX) of q = (U - ring mean)^2.  No field data are stored.

Usage: python cross_stream.py SOURCE OUT.npz   (SOURCE = URL or local .q.gz)
Layout per database README: record 1 = 4 int32 (18433, 1024, 1, 1);
record 2 = 18433*1024 float64, theta fastest, r index from the axis to the wall.
"""
import gzip, hashlib, struct, sys, urllib.request
import numpy as np

NMAX = 32
src, out = sys.argv[1], sys.argv[2]
raw = urllib.request.urlopen(src, timeout=120) if src.startswith('http') else open(src, 'rb')
sha = hashlib.sha256()


class Tee:
    def __init__(self, f):
        self.f = f
    def read(self, n=-1):
        b = self.f.read(n)
        sha.update(b)
        return b


gz = gzip.GzipFile(fileobj=Tee(raw))


def readn(n):
    b = bytearray()
    while len(b) < n:
        c = gz.read(n - len(b))
        if not c:
            raise EOFError
        b += c
    return bytes(b)


assert struct.unpack('<i', readn(4))[0] == 16
nth1, nr, a, b = struct.unpack('<4i', readn(16))
assert struct.unpack('<i', readn(4))[0] == 16
print('dims', nth1, nr, a, b, flush=True)
payload = bytearray()
while True:
    hm = struct.unpack('<i', readn(4))[0]
    payload += readn(abs(hm))
    tm = struct.unpack('<i', readn(4))[0]
    assert abs(tm) == abs(hm)
    if hm >= 0:
        break
assert len(payload) == nth1 * nr * 8
f = np.frombuffer(bytes(payload), dtype='<f8').reshape(nr, nth1)
dup = float(np.max(np.abs(f[:, -1] - f[:, 0])))
u = f[:, :-1]
m = u.mean(1)
up = u - m[:, None]
var = (up ** 2).mean(1)
flat = (up ** 4).mean(1) / var ** 2
modes = np.fft.rfft(up ** 2, axis=1)[:, :NMAX + 1]
while raw.read(1 << 20):
    pass
print('dup', dup, 'sha256(gz):', sha.hexdigest())
np.savez(out, mean=m, var=var, flat=flat, modes=modes, nth=nth1 - 1, nr=nr,
         sha=sha.hexdigest(), src=src)
