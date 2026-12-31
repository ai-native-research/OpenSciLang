"""MW-KS-013, June 2026. Offline Python 3.8+. Run python check.py.
Frames https://monarchwatch.org/radiotag/2026-first-generation/ks-15.jpg
and ks-18.jpg. NOAA https://gml.noaa.gov/grad/solcalc/main.js
All coordinates are degrees north and positive degrees WEST.
"""
from datetime import date
from functools import lru_cache
from itertools import product
from math import acos, asin, asinh, atan, cos, degrees, radians, sin, sinh, tan


def merc(lat):
    return asinh(tan(radians(lat)))


def latitude(y, south, north):
    m = merc(37) + (south-y)*(merc(43.5)-merc(37))/(south-north)
    return degrees(atan(sinh(m)))


def geometry():
    for y, low, high in [(628, 40.3, 41), (574, 41.6, 42.3)]:
        vals = [latitude(y+i, 775+j, 508+k)
                for i, j, k in product((-9, 9), (-2, 2), (-2, 2))]
        print('row', y, 'latitude', min(vals), max(vals))
        assert low < min(vals) < max(vals) < high
    distance = 6371*radians(41.6-41)
    print('meridian km', distance)
    assert distance > 66


def solar(t):
    """NOAA solar declination (rad) and equation of time (min), Julian centuries."""
    L = radians((280.46646+t*(36000.76983+.0003032*t)) % 360)
    M = radians(357.52911+t*(35999.05029-.0001537*t))
    e = .016708634-t*(.000042037+.0000001267*t)
    C = ((1.914602-t*(.004817+.000014*t))*sin(M)
         + (.019993-.000101*t)*sin(2*M) + .000289*sin(3*M))
    w = radians(125.04-1934.136*t)
    lam = L+radians(C-.00569-.00478*sin(w))
    sec = 21.448-t*(46.815+t*(.00059-.001813*t))
    eps = radians(23+(26+sec/60)/60+.00256*cos(w))
    y = tan(eps/2)**2
    eq = (y*sin(2*L)-2*e*sin(M)+4*e*y*sin(M)*cos(2*L)
          -.5*y*y*sin(4*L)-1.25*e*e*sin(2*M))
    return asin(sin(eps)*sin(lam)), 4*degrees(eq)


def event(day, lat, west, z, sign):
    """UTC minutes from date midnight. Keep sunsets above 1440 unwrapped."""
    offset = date(2026, 6, day).toordinal()+1721424.5-2451545
    p = radians(lat)
    m = 720+4*west
    for _ in range(12):
        dec, eq = solar((offset+m/1440)/36525)
        h = acos((cos(radians(z))-sin(p)*sin(dec))/(cos(p)*cos(dec)))
        new = 720+4*west-eq+sign*4*degrees(h)
        if abs(new-m) < 1e-8:
            return new
        m = new
    raise ArithmeticError('event iteration')


@lru_cache(None)
def duration(day, lat, west, z):
    return 60*(event(day, lat, west, z, 1)-event(day, lat, west, z, -1))


def audit(z):
    print('zenith', z, 'seconds. Day, backward min/max, forward min/max')
    grid = list(product([i/10 for i in range(410, 417)], range(90, 98)))
    def gain(day, lat, west):
        return duration(day, lat, west, z)-duration(day-1, lat, west, z)
    for d in range(4, 10):
        vals = [[gain(i, *p) for p in grid] for i in (d, d+1)]
        print(d, *(f'{v:.4f}' for row in vals for v in (min(row), max(row))))
        if z == 90.833 and d >= 6:
            assert max(map(max, vals)) < 57
    for d, x in [(6, 40.7), (9, 42)]:
        print('sample day, N, W, duration, backward, forward', d, x, 95,
              *(f'{v:.4f}' for v in (duration(d,x,95,z),gain(d,x,95),gain(d+1,x,95))))
    # Latitude monotonicity reduces the endpoint comparison to inner edges.
    west = [i/10 for i in range(900, 971)]
    a = max(duration(6, 41, w, z) for w in west)
    b = min(duration(9, 41.6, w, z) for w in west)
    print('start max, end min, difference, third, padded third',
          *(f'{v:.4f}' for v in (a,b,b-a,(b-a)/3,(b-a-1)/3)))
    assert b-a-1 > 180
    duration.cache_clear()


if __name__ == '__main__':
    geometry()
    for zenith in (90.833, 96):
        audit(zenith)
