#!/usr/bin/env python3
"""Stream one Plot3D cylindrical-shell file (gzip, Fortran sequential, little
endian) of the Rome pipe DNS database and reduce it to per-axial-station sums.

Usage: python shell_stream.py SOURCE DTYPE OUT.npz
  SOURCE  URL (http/https) or local .q.gz path
  DTYPE   f4 or f8 (per database README)
Writes per axial station k (theta duplicate point dropped):
  s1..s4[k] = sum_i U^p,  modes_u[k,n], modes_u2[k,n] = rfft over theta of U, U^2
  for n = 0..NMAX.  No field data are stored.
"""
import gzip, hashlib, struct, sys, urllib.request
import numpy as np

NMAX = 16
src, dt, out = sys.argv[1], sys.argv[2], sys.argv[3]
dtype = np.dtype('<' + dt)
isz = dtype.itemsize

if src.startswith('http'):
    raw = urllib.request.urlopen(src, timeout=120)
else:
    raw = open(src, 'rb')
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
            raise EOFError('unexpected EOF')
        b += c
    return bytes(b)


# record 1: 4 int32
h = struct.unpack('<i', readn(4))[0]
assert h == 16, h
dims = struct.unpack('<4i', readn(16))
assert struct.unpack('<i', readn(4))[0] == 16
nth1, one, nz, one2 = dims
nth = nth1 - 1
print('dims', dims, flush=True)

rowbytes = nth1 * isz
s = np.zeros((4, nz))
mu = np.zeros((nz, NMAX + 1), complex)
mu2 = np.zeros((nz, NMAX + 1), complex)
dupmax = 0.0
umin, umax = np.inf, -np.inf
buf = bytearray()
k = 0
total = 0
nsub = 0
while True:  # gfortran subrecords: negative head marker => continued
    hm = struct.unpack('<i', readn(4))[0]
    L = abs(hm)
    nsub += 1
    left = L
    while left > 0:
        c = gz.read(min(left, 1 << 24))
        if not c:
            raise EOFError('EOF in record 2')
        left -= len(c)
        buf += c
        nrow = len(buf) // rowbytes
        if nrow:
            a = np.frombuffer(bytes(buf[:nrow * rowbytes]), dtype=dtype).astype(np.float64).reshape(nrow, nth1)
            del buf[:nrow * rowbytes]
            dupmax = max(dupmax, float(np.max(np.abs(a[:, -1] - a[:, 0]))))
            u = a[:, :nth]
            umin = min(umin, float(u.min())); umax = max(umax, float(u.max()))
            u2 = u * u
            s[0, k:k + nrow] = u.sum(1)
            s[1, k:k + nrow] = u2.sum(1)
            s[2, k:k + nrow] = (u2 * u).sum(1)
            s[3, k:k + nrow] = (u2 * u2).sum(1)
            mu[k:k + nrow] = np.fft.rfft(u, axis=1)[:, :NMAX + 1]
            mu2[k:k + nrow] = np.fft.rfft(u2, axis=1)[:, :NMAX + 1]
            k += nrow
            if k % 2048 < nrow:
                print('rows', k, '/', nz, flush=True)
    total += L
    tm = struct.unpack('<i', readn(4))[0]
    assert abs(tm) == L, (tm, L)
    if hm >= 0:
        break
assert k == nz and len(buf) == 0, (k, nz, len(buf))
assert total == nth1 * nz * isz, (total, nth1 * nz * isz)
rest = gz.read()
while raw.read(1 << 20):
    pass
print('trailing bytes after record 2:', len(rest), 'subrecords:', nsub)
print('theta-duplicate max |diff|:', dupmax, ' U range:', umin, umax)
print('sha256(gz):', sha.hexdigest())
np.savez(out, s=s, mu=mu, mu2=mu2, nth=nth, nz=nz, dupmax=dupmax,
         sha=sha.hexdigest(), src=src)
