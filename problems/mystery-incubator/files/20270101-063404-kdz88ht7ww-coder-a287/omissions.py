"""python -B omissions.py PATH_TO_ATF with routes.py alongside."""
import sys
from fractions import Fraction as F
from itertools import combinations, product
from routes import read, tablet, X, Y, T, amount, COUNT, CAP


def masks(table, drop):
    parts, targets = table
    keep = [k for k in parts if k.split('@')[0] not in drop]
    free = [k for k in keep if '@' not in k]
    for bits in product((0, 1), repeat=len(free)):
        dest = dict(zip(free, bits))
        frame = tuple(k for k in keep if dest.get(k, 1))
        eq = []
        for b, t in enumerate(targets):
            c, d, a, h = map(sum, zip((0,)*4, *(parts[k] for k in keep
                                               if dest.get(k, 1) == b)))
            eq.append((d, a, h, t-c))
        yield frame, eq


def solve(x, y, bound):
    # X total D*d + A*a = R. Express D times each residual as u+v*a.
    D, A, H, R = map(sum, zip(*x))
    assert H == 0
    if D == 0:
        assert R*9 > A*bound  # dropping X o4,o6,o8 requires 2a=40
        return
    lo, hi = 0, bound/9
    positive = [(R, -A)]
    h = (D, 0)  # arbitrary h=1 if Y o9 is absent
    for d, a, n, r in x + y:
        u, v = D*r-d*R, d*A-D*a
        if n:
            assert n == 1
            h = u, v
            positive.append(h)
        elif v:
            root = F(-u, v)
            lo, hi = max(lo, root), min(hi, root)
        elif u:
            return
        if lo > hi:
            return
    # Intersect closed half-lines, then enforce strict positivity at midpoint.
    for u, v in positive + [(D*bound-5*R, 5*A-9*D)]:
        if v > 0:
            lo = max(lo, F(-u, v))
        elif v < 0:
            hi = min(hi, F(-u, v))
        elif u < 0:
            return
    if lo > hi:
        return
    a = (lo+hi)/2
    d = (R-A*a)/D
    h = (h[0]+h[1]*a)/D
    if min(d, a, h) > 0:
        assert 5*d+9*a <= bound
        assert all(i*d+j*a+k*h == r for i,j,k,r in x+y)
        return d, a, h


def run(path):
    rows = read(path)
    tables = [tablet(rows, p) for p in (X, Y)]
    bound = amount(rows[T, 'r1'], CAP)
    assert (amount(rows[T, 'o3'], COUNT),
            sum(amount(rows[T, k], COUNT) for k in ('o4','o6')), bound) == (5,9,F(59,2))
    keys = [(i,k) for i,(parts,_) in enumerate(tables)
            for k in dict.fromkeys(name.split('@')[0] for name in parts)]
    assert len(keys) == 16
    print("omitted tested feasible")
    for size in range(4):
        tested = feasible = cases = 0
        for drop in combinations(keys, size):
            choices = [list(masks(t, {k for j,k in drop if j == i}))
                       for i,t in enumerate(tables)]
            hits = []
            for (fx,x), (fy,y) in product(*choices):
                rates = solve(x, y, bound)
                if rates:
                    hits.append((fx, fy, *rates))
            n = len(choices[0])*len(choices[1])
            print(','.join('XY'[i]+k for i,k in drop) or '-', n, len(hits))
            for fx,fy,d,a,h in hits:
                print("  framed X", ','.join(fx), "Y", ','.join(fy), "d a h", d,a,h)
            tested += n
            feasible += len(hits)
            cases += bool(hits)
        print("size", size, "tested", tested, "feasible", feasible, "sets", cases)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Enable assertions")
    run(sys.argv[1])

