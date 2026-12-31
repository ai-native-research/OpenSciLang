from math import *
from datetime import date
from itertools import product
def lat(y,a,b):
    def m(x):return asinh(tan(radians(x)))
    return degrees(atan(sinh(m(40)+(a-y)/(a-b)*(m(43.5)-m(40)))))
for err in (0,4,9):
    print(err,max(lat(628-err,a,b) for a,b in product([653,657],[506,510])),min(lat(574+err,a,b) for a,b in product([653,657],[506,510])))
def dec(d):
    t=(date(2026,6,1)-date(2000,1,1)).days+d-1
    g=radians(357.529+.98560028*t)
    L=radians(280.459+.98564736*t+1.915*sin(g)+.020*sin(2*g))
    return asin(sin(radians(23.439-.00000036*t))*sin(L))
def length(p,d):
    x=radians(p)
    z=dec(d)
    return 86400/pi*acos((sin(radians(-50/60))-sin(x)*sin(z))/(cos(x)*cos(z)))
def delta(p,d):return length(p,d)-length(p,d-1)

# d=6 at June 6 12 UTC. Enclose each cell by monotonicity of length.
def upper(p,start,end=10.5):
    return max(length(p,(i+1)/5000)-length(p,i/5000-1)
               for i in range(round(start*5000),round(end*5000)))+.001
for err,lo,hi in [(4,40.85,41.80),(9,40.95,41.65)]:
    for a,b in product([653,657],[506,510]):
        assert lat(628-err,a,b)<lo<hi<lat(574+err,a,b)
    print('belt',lo,hi,'km',round(110*(hi-lo),3))
    assert upper(hi,5.5)+.5<60
for first in (4,5,6,7):
    for phase in (-.5,90/360):
        print('first, phase, upper seconds to June 10.5 at 41.3 and 41.8',
              first,phase,*[round(upper(p,first+phase),4) for p in (41.3,41.8)])
assert upper(41.3,5.25)+.5<60
assert delta(40.85,4.25)>60 and delta(40.85,4.5)>60

# Optional independent event-time audit only. No external imports by default.
import sys
if '--audit' in sys.argv:
    import ephem as e
    print('audit',e.__version__)
    def events(p,w,d):
        o=e.Observer()
        o.lat,o.lon,o.horizon=map(str,(p,-w,-50/60))
        o.pressure=0
        o.date=e.Date('2026/6/1')+d-1+w/360
        s=e.Sun()
        return 86400*(o.next_setting(s,use_center=True)-o.next_rising(s,use_center=True))
    diffs=[]
    for d in range(4,11):
        audit=[]
        for p,w in product([40.85,41.3,41.5,41.8],[-180,-120,-60,0,60,90,95,100,120,180]):
            gain=events(p,w,d)-events(p,w,d-1)
            diffs.append(abs(gain-delta(p,d+w/360)))
            audit.append(gain)
        print(d,min(audit),max(audit))
    print('max absolute discrepancy',max(diffs))

