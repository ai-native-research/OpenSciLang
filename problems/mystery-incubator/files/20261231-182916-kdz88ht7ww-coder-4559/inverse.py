"""Run with Python 3. Angles at the function boundaries are degrees."""
from math import sin, cos, tan, atan, atan2, radians, degrees, sqrt

phi = radians(42 + 17/60)
s, c = sin(phi), cos(phi)

def inverse(turn, span):
    a = radians(span/2)
    return degrees(atan((s*cos(a) - sin(a)/tan(radians(turn/2)))/c))

def az(H, delta):
    H = radians(H)
    return degrees(atan2(sin(H), s*cos(H)-c*tan(radians(delta))))

def maximum(delta, span):
    return 2*az(span/2, delta)

if __name__ == '__main__':
    print('turn | min delta 90 | min delta 91 | change | slope at 90')
    for t in (157.5, 155, 150, 147.5, 147, 145, 140, 137.5, 137, 135, 130, 125, 120):
        d, e = (inverse(t, w) for w in (90, 91))
        slope = cos(radians(d))**2/(2*sqrt(2)*c*sin(radians(t/2))**2)
        print(f'| {t} | {d:.4f} | {e:.4f} | {e-d:.4f} | {slope:.4f} |')
        for w, dec in ((90,d),(91,e)):
            assert abs(maximum(dec,w)-t) < 1e-10
    for w in (90, 91):
        for d in (0, 10, 15, 20, 23.44, 24):
            print(w,d,round(maximum(d,w),6))
            for i in range(1001):
                h = w*i/1000
                assert az(w-h,d)-az(-h,d) <= maximum(d,w)+1e-10
