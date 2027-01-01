"""python -B joint.py ../starter_data/proto_elamite.atf"""
import sys
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from itertools import permutations
from math import factorial, prod

if len(sys.argv) != 2 or not __debug__:
    sys.exit(__doc__)
sys.dont_write_bytecode = True
# Both originals consume argv and run their reference tests on import.
with redirect_stdout(StringIO()) as singles:
    import predict as s
with redirect_stdout(StringIO()) as multis:
    import multi as m

assert s.EXPECTED == m.EXPECTED and s.tables == m.tables
assert list(s.tests) == m.names and not s.O.keys() & m.O.keys()
print("ATF SHA256", s.EXPECTED)
print("Match obverse table set, reverse table set and exact reverse field count")

def component(module, label):
    groups = defaultdict(list)
    for i in module.O:
        length = len(next(iter(module.R[i].values())))
        assert (length == 1) == (module is s)
        groups[tuple(module.O[i]), tuple(module.R[i]), length].append(i)
    sizes = list(map(len, groups.values()))
    mass = prod(factorial(n) for n in sizes)
    print(label, "records", sum(sizes), "strata", len(sizes),
          "movable", sum(n for n in sizes if n > 1), "assignments", mass)
    totals = [[1] for _ in m.names]
    for g in groups.values():
        if module is s:
            # predict.ds ends on the reduced sample. Recompute on all 72.
            local = [s.distribution(g, t) for t in s.tests.values()]
        else:
            local = [[0]*(len(g)+1) for _ in m.names]
            for perm in permutations(g):
                for k, h in enumerate(m.stats(g, perm)):
                    local[k][h] += 1
        totals = list(map(s.convolution, totals, local))
    obs = ([sum(s.M[i,i] in t for i in s.O) for t in s.tests.values()]
           if module is s else m.stats(m.O, m.O))
    assert all(sum(d) == mass for d in totals)
    return list(zip(obs, totals)), sizes

a, sa = component(s, "single")
b, sb = component(m, "multi")
sizes = sa + sb
mass = prod(factorial(n) for n in sizes)
print("joint records", sum(sizes), "strata", len(sizes),
      "movable", sum(n for n in sizes if n > 1), "assignments", mass)
assert sum(sizes) == 98
assert [x+y for (x,_),(y,_) in zip(a,b)] == [36,52,64,16,28,12]

def summary(x, d):
    assert d[x] and min(d) >= 0
    return Fraction(sum(i*w for i,w in enumerate(d)), sum(d)), Fraction(sum(d[x:]), sum(d))

# First single table retains sums. Last multi table conditions on length.
sr = singles.getvalue().split("test observed")[1].splitlines()[1:7]
mr = multis.getvalue().split("test observed")[-1].splitlines()[1:7]
print("test single_obs single_mean single_upper_p multi_obs multi_mean multi_upper_p")
joint = []
for name, (x,u), (y,v), row, ref in zip(m.names,a,b,sr,mr,strict=True):
    f, g = row.split(), ref.split()
    mu, pu = summary(x,u)
    mv, pv = summary(y,v)
    assert f[:3] == [name,str(x),"%.6f"%mu] and Fraction(f[-1]) == pu
    assert g[:2] == [name,str(y)] and list(map(Fraction,g[4:6])) == [mv,pv]
    assert g[6:] == [f"{i}:{w}" for i,w in enumerate(v) if w]
    print(name,x,mu,pu,y,mv,pv)
    d = s.convolution(u,v)
    mean,p = summary(x+y,d)
    assert sum(d) == mass and mean == mu+mv
    assert p == Fraction(sum(w*sum(v[max(0,x+y-i):]) for i,w in enumerate(u)),mass)
    joint.append((name,x+y,mean,p))
print("Verified all six component tests and joint tails.")
print("joint_test observed mean upper_p exact_mean exact_upper_p")
for name,x,mean,p in joint:
    print(name,x,"%.8f %.10g"%(mean,p),mean,p)
