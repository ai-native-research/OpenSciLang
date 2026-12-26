"""Own checks of the explicit parts of lj-nine-directions (not the 10-point exclusion).

Dot window: A=469/1000, B=530/1000, C=-104/1000; near pairs t in [A,B], far t in [-1,C].
Exact rational tests use sign-preserving squares: t in window  <=>  D|D|/(|x|^2|y|^2)
compared with the same transform of the thresholds (t -> t|t| is increasing).
Angles are printed with mpmath at 50 digits (high precision, not interval arithmetic).
"""
from fractions import Fraction as Fr
from itertools import combinations, product
import mpmath as mp
mp.mp.dps = 50
A, B, C = Fr(469, 1000), Fr(530, 1000), Fr(-104, 1000)
sq = lambda t: t * abs(t)
def ok(fail):
    if not fail: raise SystemExit("CHECK FAILED")

def deg(t):
    return mp.degrees(mp.acos(mp.mpf(t.numerator) / t.denominator))

print("acos B, A, C (deg):", *(mp.nstr(deg(x), 12) for x in (B, A, C)))

def classify(vs):
    near = far = bad = 0
    angs_n, angs_f = [], []
    for x, y in combinations(vs, 2):
        D = sum(a * b for a, b in zip(x, y))
        z = Fr(D * abs(D), sum(a*a for a in x) * sum(b*b for b in y))
        ang = mp.degrees(mp.acos(D / mp.sqrt(sum(a*a for a in x) * sum(b*b for b in y))))
        if sq(A) <= z <= sq(B):
            near += 1; angs_n.append(ang)
        elif z <= sq(C):
            far += 1; angs_f.append(ang)
        else:
            bad += 1
            # classify by angle for the other windows
            (angs_n if ang < 90 else angs_f).append(ang)
    return near, far, bad, angs_n, angs_f

nine = [(20,-56,80),(-33,-94,8),(10,40,91),(6,86,-51),(4,2,-100),(83,26,-49),
        (-52,81,27),(-76,34,-55),(89,5,46)]
n, f, b, an, af = classify(nine)
print("nine: near", n, "far", f, "outside window", b,
      "near angles [%s, %s]" % (mp.nstr(min(an), 9), mp.nstr(max(an), 9)), "min far", mp.nstr(min(af), 9))
ok(b == 0 and n + f == 36)
ok(min(an) >= 58 and max(an) <= 62 and min(af) >= 96)

def expand(rows):
    out = []
    for r in rows:
        for (x, y, z) in r:
            for sy, sz in product((1, -1), repeat=2):
                v = (x, y * sy, z * sz)
                if v not in out: out.append(v)
    return out
A10 = expand([[(17,27,0)], [(5,0,3)], [(1,17,28)], [(-7,15,0)]])
B10 = expand([[(361,500,0)], [(1633,0,1000)], [(622,6135,10000)], [(-9,20,0)]])
C10 = [(3361744,-159447,2161771),(1125213,3295587,1967994),(-2784515,2056743,2004068),(-2619746,-2054755,2216961),(1053637,-3265352,2056047),(3275440,2063854,-1005981),(3213101,-2050795,-1212526),(-3882627,-204267,-939936),(1333878,168898,-3767259),(-28323,205705,3994607)]
D10 = [(3419327,-153,2075620),(1185556,3297505,1928968),(-2559995,2297159,2041931),(-2868034,-1843443,2091912),(1032896,-3250392,2089994),(3172084,-2114477,-1211143),(-3794271,497602,-1164432),(-990959,3529769,-1599603),(1645959,958617,-3517367),(0,0,4000000)]
E10 = [(3358938,-108820,2169261),(1110493,3334203,1910470),(-2801684,2083183,1952156),(-2630022,-2023945,2233076),(1054817,-3228196,2113317),(3267687,2055163,-1048107),(3218227,-2062791,-1178097),(-3873374,-228376,-972016),(1318940,103319,-3774881),(-44170,271101,3990558)]
for name, vs in (("A10", A10), ("B10", B10), ("C10", C10), ("D10", D10), ("E10", E10)):
    ok(len(vs) == 10)
    n, f, b, an, af = classify(vs)
    print(name, "pairs near-ish", len(an), "far-ish", len(af), "outside rational window", b,
          "min/max near angle", mp.nstr(min(an), 10), mp.nstr(max(an), 10), "min far angle", mp.nstr(min(af), 10))
# original window violations for C,D,E
for name, vs in (("C10", C10), ("D10", D10), ("E10", E10)):
    v = 0
    for x, y in combinations(vs, 2):
        ang = mp.degrees(mp.acos(sum(a*b for a, b in zip(x, y)) / mp.sqrt(sum(a*a for a in x)*sum(b*b for b in y))))
        if not (58 <= ang <= 62 or ang >= 96): v += 1
    print(name, "pairs violating [58,62]u[96,180]:", v)

# icosahedron control
phi = (1 + mp.sqrt(5)) / 2
ico = []
for s1, s2 in product((1, -1), repeat=2):
    for v in ((0, s1, s2 * phi), (s1, s2 * phi, 0), (s2 * phi, 0, s1)):
        ico.append(v)
dots = sorted({mp.nstr(sum(a*b for a, b in zip(x, y)) / (2 + phi), 12) for x, y in combinations(ico, 2)})
print("icosahedron normalized dots:", dots, "beta =", mp.nstr(mp.degrees(mp.acos(1/mp.sqrt(5))), 12))

# cubic lemma (section 2): d <= 2 impossible for ten points
Fc = lambda t: (10*t + 1) * (5*t + 4) ** 2
ok(Fc(B) < 279 and Fc(1) == 891 and 10*891 + 20*279 < 100*(16 + Fr(425, 3)))
ok(all(Fc(C - Fr(k, 1000) * (1 + C)) <= 0 for k in range(1001)))  # far F <= 0 on [-1,C]
print("cubic: F(B)=%s, 10F(1)+20*279=%s < %s" % (float(Fc(B)), 10*891 + 20*279, float(100*(16 + Fr(425, 3)))))

# section 1 azimuth extremes: cos z = (t-uv)/sqrt((1-u^2)(1-v^2)); increasing in t, decreasing in u,v
M = lambda x: mp.mpf(x.numerator) / x.denominator if isinstance(x, Fr) else x
def az(t, u, v):
    t, u, v = M(t), M(u), M(v)
    c = (t - u*v) / mp.sqrt((1 - u**2) * (1 - v**2))
    return mp.mpf(180) if c < -1 else mp.degrees(mp.acos(c))  # c < -1: not realizable
zn_min, zn_max, zf_min = az(B, A, A), az(A, B, B), az(C, A, A)
print("near azimuth in [%s, %s], far azimuth >= %s" % (mp.nstr(zn_min, 9), mp.nstr(zn_max, 9), mp.nstr(zf_min, 9)))
ok(zn_min > 66.5 and zn_max < 75 and zf_min > 114.5)
# brute-force monotonicity spot check on a grid
import random
random.seed(1)
for _ in range(20000):
    u = A + (B - A) * Fr(random.randint(0, 1000), 1000); v = A + (B - A) * Fr(random.randint(0, 1000), 1000)
    t = A + (B - A) * Fr(random.randint(0, 1000), 1000)
    ok(zn_min - mp.mpf('1e-30') <= az(t, u, v) <= zn_max + mp.mpf('1e-30'))
    t2 = -1 + (C + 1) * Fr(random.randint(0, 1000), 1000)
    ok(az(t2, u, v) >= zf_min - mp.mpf('1e-30'))
ok(4*75 < 360 and 2*(66.5 + 114.5) > 360 and 4*66.5 + 114.5 > 360)
# section 3: no chordless 4-cycle
ok(2 * (1 + C) < 4 * A)
# section 4: special graph, endpoints of the convex bound
s0 = Fr(847, 1000)
ok(s0 ** 2 < 1 - B ** 2)
lo_a, hi_a = 1 - 4*B*B/(1 + A), 1 - 4*A*A/(1 + B)
print("a range [%s, %s]" % (float(lo_a), float(hi_a)))
ok(lo_a > Fr(235, 1000) and hi_a < Fr(425, 1000))
ok(mp.sin(mp.radians(47)) < 0.732 and mp.cos(mp.radians(47)) > 0.6819)
T = lambda a: B * (1 + a) / s0
Z = lambda a: M(Fr(732, 1000) * T(a)) - mp.mpf('0.6819') * mp.sqrt(M(1 - a*a - T(a)**2))
I0, I1 = Fr(235, 1000), Fr(425, 1000)
P = lambda a: Fr(27, 1000) + (Fr(300, 1000) - Fr(27, 1000)) * (a - I0) / (I1 - I0)
Q = lambda a: Fr(958, 1000) + (Fr(720, 1000) - Fr(958, 1000)) * (a - I0) / (I1 - I0)
ok(Z(I0) <= 0.164 and Z(I1) <= 0.547 and Fr(164, 1000)**2 <= Fr(27, 1000) and Fr(547, 1000)**2 <= Fr(300, 1000))
ok(1 - I0**2 - P(I0) - Q(I0)**2 > 0 and 1 - I1**2 - P(I1) - Q(I1)**2 > 0)
ok((Fr(720, 1000) - Fr(958, 1000)) / (I1 - I0) == Fr(-119, 95))
# grid checks of the chain on the whole interval (numerical, 2001 points)
for k in range(2001):
    a = I0 + (I1 - I0) * Fr(k, 2000)
    zl = Fr(164, 1000) + (Fr(547, 1000) - Fr(164, 1000)) * (a - I0) / (I1 - I0)
    ok(Z(a) <= M(zl) + mp.mpf('1e-40') and zl * zl <= P(a) and 1 - a*a - P(a) - Q(a)**2 > 0)
fin = lambda t: B * (2*t*t - 1) - (1 - B) * P(t) + 2 * s0 * t * Q(t)
v0, v1 = fin(I0), fin(I1)
print("special-graph endpoint values", v0, v1, float(v0), float(v1))
ok(v0 == Fr(-642383, 6250000) and v1 == Fr(77653, 2000000) and min(v0, v1) > C)
ok(all(fin(I0 + (I1 - I0) * Fr(k, 1000)) >= min(v0, v1) for k in range(1001)))
print("all own checks passed")
