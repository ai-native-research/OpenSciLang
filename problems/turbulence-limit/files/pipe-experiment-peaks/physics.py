"""Pipe-flow observables; all distances in wall units. See README.md.
Original code by dainuofei, CC BY 4.0. No data bundled.
"""

import gzip
import re
from collections import deque
from functools import lru_cache

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator

CASES = (500, 1140, 2000, 3000, 6000, 12000)
RT = np.array([495.6, 1132.2, 1972.0, 3026.8, 6006.4, 12054.5])
WINDOWS = [(5, 40), (3, 30), (8, 25), (5, 100)]


def peak(x, v, limits=WINDOWS[0]):
    """Index, sample maximum, vertex and sensitivity. Never fit an endpoint."""
    x, v = np.asarray(x), np.asarray(v)
    assert len(x) == len(v) and np.all(np.diff(x) > 0) and np.all(np.isfinite(v))
    t = np.where((x >= limits[0]) & (x <= limits[1]))[0]
    rec = {'n': len(t), 'status': 'empty'}
    if not len(t):
        return rec
    i = t[np.argmax(v[t])]
    rec.update(y=x[i], P=v[i], idx=i)
    if i in (t[0], t[-1]):
        rec.update(status='edge')
        return rec
    rec.update(
        status='bracketed', left=x[i - 1], right=x[i + 1], margin=v[i] - max(v[i + 1], v[i - 1])
    )
    for name, trans, back in [('q', lambda z: z, lambda z: z), ('ln', np.log, np.exp)]:
        X = trans(x[i - 1 : i + 2])
        a, b, c = np.polyfit(X - X[1], v[i - 1 : i + 2], 2)
        if a < 0 and X[0] <= X[1] - b / (2 * a) <= X[-1]:
            rec[name + 'y'] = back(X[1] - b / (2 * a))
            rec[name + 'P'] = c - b * b / (4 * a)
    return rec


def summary(x, v):
    a = peak(x, v)
    out = dict(total=len(x), first=x[0], **a)
    if "idx" in a:
        out["row1"] = a["idx"] + 1
        out.pop("idx")
        i = a["idx"]
        out["secondGap"] = (
            v[i] - np.max(np.delete(v[(x >= 5) & (x <= 40)], i - np.sum(x < 5)))
            if a["n"] >= 2
            else None
        )
    if x[0] <= 15 <= x[-1]:
        out["v15lin"] = np.interp(15, x, v)
    for lo, hi in WINDOWS[1:]:
        b = peak(x, v, (lo, hi))
        name = f'w{lo}_{hi}_'
        out.update({name + k: b.get(k) for k in ["status", "P", "y"]})
    return out


def fit(rt, p):
    def solve(z):
        intercept, slope = np.linalg.lstsq(np.c_[np.ones(len(rt)), z], p, rcond=None)[0]
        assert slope > 0
        return intercept, slope

    return (*solve(np.log(rt)), *solve(-(np.asarray(rt, dtype=float) ** (-0.25))))


def predict(coeff, r):
    a, b, c, d = coeff
    return np.array([a + b * np.log(r), c - d * np.asarray(r, dtype=float) ** (-0.25)])


def interpolate(x, v, z, method='spline'):
    assert np.min(z) >= x[0] and np.max(z) <= x[-1], (x[0], np.min(z), np.max(z), x[-1])
    if method == 'linear':
        return np.interp(z, x, v)
    return {'spline': CubicSpline, 'pchip': PchipInterpolator}[method](x, v, extrapolate=False)(z)


def quad_at(x, z, j):
    """Lagrange weights at z using nodes j-1:j+2."""
    u = x[j - 1 : j + 2]
    return np.array([np.prod((z - np.delete(u, i)) / (u[i] - np.delete(u, i))) for i in range(3)])


def discard_fraction(length, wavelength):
    return 1 - np.sinc(length / wavelength) ** 2  # sinc(q)=sin(pi*q)/(pi*q)


class Profile:
    """Point statistics only. Used independently of the spectral maps."""

    def __init__(self, src, index):
        tag = CASES[index]
        self.name = 'BCDEFG'[index]
        self.rt = RT[index]
        f = src / f'Pipe_profiles_Retau{tag}.dat'
        self.x, self.u, self.v = np.loadtxt(f, comments='%', usecols=(0, 1, 3), unpack=True)
        self.header = float(
            re.search(r'Friction Reynolds number\s*=\s*([0-9.E+-]+)', f.read_text()).group(1)
        )
        self.pk = peak(self.x, self.v)

    def V(self, x, method='spline'):
        return interpolate(self.x, self.v, x, method)

    def U(self, x, method='spline'):
        return interpolate(self.x, self.u, x, method)


class Pipe(Profile):
    """Axial component only. Each positive mode appears once. A line
    average transmits the omitted n=0 component exactly."""

    def __init__(self, src, index):
        super().__init__(src, index)
        tag = CASES[index]
        with gzip.open(src / f'specth_map_Retau{tag}.dat.gz') as z:
            line = z.readline()
            m, j = map(int, re.findall(rb'\d+', z.readline()))
            assert b'w,v,u' in line.replace(b' ', b'') and j == len(self.x)
            # Keep the last 62 rows in y, enough for [3,100], never inflate
            # the full (~1.33 GB for G) text on disk.
            tail = deque(maxlen=62 * m)
            for i, row in enumerate(z, 1):
                tail.append(row)
            assert i == j * m
            s = np.loadtxt(tail, usecols=(0, 1, 4)).reshape(62, m, 3)[::-1]
        self.y = s[:, 0, 1].copy()
        assert np.all(np.diff(self.y) > 0) and self.y[-1] > 100
        assert np.max(abs(s[:, :, 1] - self.y[:, None])) < 1.0e-9
        self.n = np.arange(1, m + 1)
        self.E = s[:, :, 2] / self.n
        self.r = s[0, 0, 0] / (2 * np.pi)
        assert np.min(self.E) >= 0 and abs(self.rt / self.r - 1) < 0.001
        assert np.max(abs(s[:, :, 0] * self.n / (2 * np.pi * self.r) - 1)) < 1.0e-7
        h = src / f'specth_Retau{tag}_yp15.dat'
        l, e = np.loadtxt(h, unpack=True, usecols=(0, 4))
        assert np.max(abs(l * self.n / (2 * np.pi * self.r) - 1)) < 1.0e-7
        self.single = e / self.n
        k = np.searchsorted(self.y, 15)
        self.err15 = np.sum(abs(quad_at(self.y, 15, k) @ self.E[k - 1 : k + 2] - self.single))
        self.near15 = np.sum(quad_at(self.y, 15, k - 1) @ self.E[k - 2 : k + 1] - self.single)
        assert (
            np.max(abs(np.sort(np.argsort(abs(self.y - 15))[:3]) - np.arange(k - 2, k + 1))) == 0
        )
        assert self.err15 < 1.0e-7

    # The six input spectra live throughout one run. Bound cached arrays across them.
    @lru_cache(maxsize=96)  # noqa: B019
    def loss_grid(self, L, wall=False):
        wave = 2 * np.pi * (self.r - (0 if wall else self.y[:, None])) / self.n
        return np.sum(self.E * discard_fraction(L, wave), axis=1)

    def loss(self, L, x, method='spline', wall=False):
        return interpolate(self.y, self.loss_grid(L, wall), x, method)

    def slice15(self, L):
        wave = 2 * np.pi * (self.r - 15) / self.n
        return self.single @ discard_fraction(L, wave)

    def audit(self):
        y = self.y
        t = (y >= 5) & (y <= 40)
        rem = self.V(y[t]) - self.E[t].sum(axis=1)
        near = np.abs(self.x[: len(y)] - y)[t]
        return dict(
            case=self.name,
            re=self.rt,
            header=self.header,
            r_spec=self.r,
            m=len(self.n),
            y_grid_gap=max(near),
            min_rem=np.min(rem),
            max_rem=np.max(rem),
            l1_slice=self.err15,
            nearest_bias=self.near15,
            slice_sum=self.single.sum(),
            v15=self.V(15),
            d21=self.slice15(21),
            map_d21=self.loss(21, 15),
            **summary(self.x, self.v),
        )


class Reference:
    """Either a single DNS case, or a log-Re interpolation between two.
    Above G, this is explicitly a fixed G transfer, not DNS at the test Re."""

    def __init__(self, pipes, r, force=None):
        if not np.isfinite(r) or r < RT[0]:
            raise ValueError(f'No reference below B ({RT[0]}) or at nonfinite Re.')
        if force is not None:
            self.cases = [(pipes[force], 1.0)]
            self.label = pipes[force].name + '_fixed'
        elif r > RT[-1]:
            self.cases = [(pipes[-1], 1.0)]
            self.label = 'G_fixed'
        else:
            j = np.searchsorted(RT, r)
            if r == RT[j]:
                self.cases = [(pipes[j], 1.0)]
                self.label = pipes[j].name
                self.p3 = pipes[j].pk['qP']
                return
            w = np.log(r / RT[j - 1]) / np.log(RT[j] / RT[j - 1])
            self.cases = [(pipes[j - 1], 1 - w), (pipes[j], w)]
            self.label = pipes[j - 1].name + pipes[j].name
        self.p3 = sum(w * q.pk['qP'] for q, w in self.cases)

    def apply(self, fn, *args, **kwargs):
        return sum(w * getattr(q, fn)(*args, **kwargs) for q, w in self.cases)


def fixed_grid_range(p, x, lo, hi):
    """Enclose max of one fixed profile at moving grid sites, minus P3.
    Each nominal x can be scaled by any factor in [lo,hi]. This also
    encloses the special case of one shared factor. Include every interior
    stationary point of the cubic spline. Only [5,40] can enter the peak."""
    always = (lo * x >= 5) & (hi * x <= 40)
    ever = (hi * x >= 5) & (lo * x <= 40)
    assert lo <= hi and np.any(always)
    curve = CubicSpline(p.x, p.v, extrapolate=False)
    roots = curve.derivative().roots(extrapolate=False)

    def end(q, op):
        l, h = max(5.0, lo * q), min(40.0, hi * q)
        arg = np.r_[l, h, roots[(roots > l) & (roots < h)]]
        return op(curve(arg)) - p.pk['qP']

    return [max(end(q, op) for q in x[mask]) for mask, op in [(always, min), (ever, max)]]


def disk_rule(n=64):
    """Uniform circular cross-section projected onto the wall normal.
    Gauss-Chebyshev (second kind), diameter 1, variance 1/16."""
    a = np.arange(1, n + 1) * np.pi / (n + 1)
    return 0.5 * np.cos(a), 2 * np.sin(a) ** 2 / (n + 1)


def ldv_at(ref, y, L, n=64):
    # No clipping or reflecting a measurement volume that crosses the wall.
    assert y > L / 2
    pos, weight = disk_rule(n)
    xx = y + L * pos
    u = ref.apply('U', xx)
    v = ref.apply('V', xx)
    V0 = ref.apply('V', y)
    within = weight @ v
    shear = weight @ ((u - weight @ u) ** 2)
    up = sum(w * CubicSpline(q.x, q.u)(y, 1) for q, w in ref.cases)
    vpp = sum(w * CubicSpline(q.x, q.v)(y, 2) for q, w in ref.cases)
    return {
        'DNS': V0,
        'd_shear': shear,
        'd_within': within - V0,
        'disk': within + shear,
        'taylor': V0 + L * L * (up * up / 16 + vpp / 32),
    }


def self_test():
    # Check inclusive anchors, the nature of extrapolation and invalid inputs.
    from types import SimpleNamespace

    anchors = [SimpleNamespace(name=k, pk={'qP': i + 1}) for i, k in enumerate('BCDEFG')]
    for j, r in enumerate(RT):
        obj = Reference(anchors, r)
        assert obj.label == anchors[j].name and obj.p3 == j + 1
    assert Reference(anchors, np.nextafter(RT[-1], np.inf)).label == 'G_fixed'
    assert Reference(anchors, np.nextafter(RT[0], np.inf)).label == 'BC'
    for r in (np.nextafter(RT[0], -np.inf), np.nan, np.inf):
        try:
            Reference(anchors, r)
        except ValueError:
            continue
        raise AssertionError('Invalid reference accepted.')
    # Known vertex on a nonuniform grid with a larger, excluded outer peak.
    x = np.array([1, 6, 10, 14, 17, 28, 49, 85])
    v = 9 - 0.01 * (x - 15) ** 2
    v[-1] = 14
    a = peak(x, v)
    assert abs(a["qy"] - 15) < 1e-10 and abs(a["qP"] - 9) < 1e-10
    assert peak(x[3:], v[3:])['status'] == 'edge'
    assert peak(x[-2:], v[-2:])['status'] == 'empty'
    # A zero-length wire removes nothing; a full period vanishes. Midpoint
    # average of a real sinusoid at several phases gives the same variance ratio.
    assert discard_fraction(0, 7) == 0 and discard_fraction(7, 7) == 1
    phi = 2 * np.pi * np.arange(16) / 16
    cells = (np.arange(16384) + 0.5) / 16384 - 0.5
    m = np.mean(np.cos(phi[:, None] + 2 * np.pi * 0.36 * cells), axis=1)
    assert abs(2 * m.var() - (1 - discard_fraction(0.36, 1))) < 5e-9
    s, w = disk_rule()
    assert abs(w.sum() - 1) + abs(w @ s) + abs(w @ (s * s) - 1 / 16) < 1e-12
    assert abs((w @ ((7 + 3 * s - w @ (7 + 3 * s)) ** 2)) - 9 / 16) < 1e-12
    for k in range(2):
        p = predict((3, 0.7, 11, 17), RT)[k]
        q = predict(fit(RT, p), RT)
        assert np.max(abs(q[k] - p)) < 1e-11 and np.max(abs(q[1 - k] - p)) > 0.02
