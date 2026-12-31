"""Python 3, standard library. All positions hypothetical, degrees east positive."""
from datetime import date
from math import radians as rad, degrees as deg, asin, atan2, sin, cos, acos, hypot

def event(day, p, sign):
    lat, lon = p
    f = rad(lat)
    t = 43200 - lon*240 + sign*27000
    for _ in range(6):
        d = (date(2026,6,day)-date(2000,1,1)).days - .5 + t/86400
        g = rad(357.529 + .98560028*d)
        q = 280.459 + .98564736*d
        L = rad(q + 1.915*sin(g) + .020*sin(2*g))
        e = rad(23.439 - .00000036*d)
        dec = asin(sin(e)*sin(L))
        ra = deg(atan2(cos(e)*sin(L), cos(L)))
        eq = (q-ra+180)%360-180
        H = deg(acos((sin(rad(-50/60))-sin(f)*sin(dec))/(cos(f)*cos(dec))))
        t = 43200 + 240*(sign*H-lon-eq)
    return t  # UTC seconds from date 00:00, sunset can exceed 86400

def length(d,a,b):
    return event(d,b,1)-event(d,a,-1)

def excess(d,a,b,c):
    return length(d,b,c)-length(d-1,a,b)-60

def clock(s):
    h,r = divmod(round(s),3600)
    return '%02d:%02d:%02d'%(h,r//60,r%60)

def run(name,path):
    print(name,'June, dawn, dusk, km, rise/set CDT, duration s, gain s, fixed at dawn s')
    gains = []
    for d,(a,b) in enumerate(zip(path,path[1:]),6):
        km = 111.2*hypot(b[0]-a[0],cos(rad((a[0]+b[0])/2))*(b[1]-a[1]))
        G = excess(d,path[d-7],a,b)+60 if d>6 else None
        if G is not None: gains.append(G)
        fixed = length(d,a,a)-length(d-1,a,a)
        print(d,a,b,round(km,2),clock(event(d,a,-1)-18000),clock(event(d,b,1)-18000),
              round(length(d,a,b),2),round(G,2) if G is not None else '-',round(fixed,2))
    return gains

P = [(39.80,-95.25),(40.65,-95.22),(41.09,-95.18),(41.53,-95.14),(41.97,-95.10)]
Q = P.copy()
Q[2] = (41.09,-95.68)
assert min(run('A',P))>60
assert min(run('B',Q))<60
print('fixed site range per date, 0.05 deg grid')
for d in range(6,10):
    grid = [(i/20,j/20) for i in range(796,841) for j in range(-1920,-1890+1)]
    F = [length(d,p,p)-length(d-1,p,p) for p in grid]
    print(d,round(min(F),2),round(max(F),2))
    assert max(F)<60

def threshold(d,b,prior):
    def test(km):
        x,y = b
        return excess(d,(x-prior*km/111.2,y),b,(x+km/111.2,y))
    lo,hi = 0.,20.
    assert test(lo)<0<test(hi)
    for _ in range(40):
        m = (lo+hi)/2
        if test(m)>0: hi=m
        else: lo=m
    return hi

print('ending date, deficit s, equal steps km/day, after rest km')
for d,b in enumerate(P[1:4],7):
    print(d,*[round(x,4) for x in (-excess(d,b,b,b),threshold(d,b,1),threshold(d,b,0))])

# Simultaneous equal steps June 7-9 following a stationary June 6
def worst(km):
    x,y=P[1]
    p=[P[1]]+[(x+i*km/111.2,y) for i in range(4)]
    return min(excess(d,*p[d-7:d-4]) for d in range(7,10))
lo,hi=0.,20.
for _ in range(40):
    m=(lo+hi)/2
    if worst(m)>0: hi=m
    else: lo=m
print('common step after rest, km/day',round(hi,5), '5 km/day margin',worst(5))
assert worst(lo)<=0<worst(hi)

from itertools import product
assert min(run('meridian',[(x,-95.2) for x,y in P]))>60
for d in range(7,10):
    corners = [[(x+i,y+j) for i,j in product((-.05,.05),(-.1,.1))]
               for x,y in P[d-7:d-4]]
    minimum=min(60+excess(d,*abc) for abc in product(*corners))
    print('A corners minimum',d,round(minimum,2))
    assert minimum>60
