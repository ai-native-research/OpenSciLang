#!/usr/bin/env python3
"""Independent reducer for one Rome pipe-DNS wall-parallel shell file.

Usage: python -I reduce_shell.py SRC DTYPE OUT.npz
  SRC   path to .q.gz file, or '-' for gzip stream on stdin
  DTYPE f4 or f8 (little endian), per the database README
Format (README): Fortran sequential unformatted; record 1 = 4 int32
(Ntheta+1, 1, Nz, 1); record 2 = (Ntheta+1)*Nz reals, theta fastest; last
theta point duplicates the first. Record 2 may be split into gfortran
sub-records (negative length marker = more sub-records follow).

Stored (no field data): per axial row k: a1[k]=sum_theta U, a2[k]=sum_theta U^2
(duplicate theta point dropped); per theta column: c1, c2 (sums over z);
block sums b1, b2 on a NB x NB grid of (z-block, theta-block).
"""
import gzip, hashlib, struct, sys
import numpy as np

NB = 32
src, dt, out = sys.argv[1], sys.argv[2], sys.argv[3]
dtype = np.dtype('<' + dt)
sha = hashlib.sha256()


class Hashing:
    def __init__(self, f):
        self.f = f

    def read(self, n=-1):
        b = self.f.read(n)
        sha.update(b)
        return b


raw = sys.stdin.buffer if src == '-' else open(src, 'rb')
gz = gzip.GzipFile(fileobj=Hashing(raw), mode='rb')


def exact(n):
    parts, got = [], 0
    while got < n:
        c = gz.read(n - got)
        if not c:
            raise EOFError
        parts.append(c)
        got += len(c)
    return b''.join(parts)


m1 = struct.unpack('<i', exact(4))[0]
dims = struct.unpack('<4i', exact(16))
m2 = struct.unpack('<i', exact(4))[0]
assert m1 == m2 == 16, (m1, m2)
nt1, _, nz, _ = dims
nt = nt1 - 1
assert nt % NB == 0 and nz % NB == 0
print('dims', dims, flush=True)
row = nt1 * dtype.itemsize
a1 = np.zeros(nz); a2 = np.zeros(nz)
c1 = np.zeros(nt); c2 = np.zeros(nt)
b1 = np.zeros((NB, NB)); b2 = np.zeros((NB, NB))
dup = 0.0
k = 0
pend = b''
nrec = 0
while True:
    head = struct.unpack('<i', exact(4))[0]
    nrec += 1
    left = abs(head)
    while left:
        c = gz.read(min(left, 1 << 25))
        if not c:
            raise EOFError
        left -= len(c)
        pend += c
        n = len(pend) // row
        if n:
            u = np.frombuffer(pend[:n * row], dtype=dtype).reshape(n, nt1).astype(np.float64)
            pend = pend[n * row:]
            dup = max(dup, float(np.abs(u[:, -1] - u[:, 0]).max()))
            u = u[:, :nt]
            uu = u * u
            a1[k:k + n] = u.sum(1); a2[k:k + n] = uu.sum(1)
            c1 += u.sum(0); c2 += uu.sum(0)
            zb = (np.arange(k, k + n) * NB) // nz
            tb = u.reshape(n, NB, nt // NB).sum(2)
            tb2 = uu.reshape(n, NB, nt // NB).sum(2)
            np.add.at(b1, zb, tb); np.add.at(b2, zb, tb2)
            k += n
    tail = struct.unpack('<i', exact(4))[0]
    assert abs(tail) == abs(head)
    if head > 0:
        break
assert k == nz and not pend
rest = gz.read()
while raw.read(1 << 20):
    pass
print('rows', k, 'subrecords', nrec, 'trailing', len(rest), 'dup', dup)
print('sha256', sha.hexdigest())
np.savez(out, a1=a1, a2=a2, c1=c1, c2=c2, b1=b1, b2=b2, nt=nt, nz=nz,
         dup=dup, sha=sha.hexdigest())
