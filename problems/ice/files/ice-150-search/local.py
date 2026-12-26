"""Local minimum certificates for the published 150-water candidates.

Uses real-ball arithmetic and exact integer matrix products for the checks.
NumPy only proposes centers and factors. See README.md for the argument.
dainuofei, CC BY 4.0.
"""
import argparse
import sys

from sources import stored, HERE, POTS, require, rows, frames as xyz
from certify import frames, verify, B, connected
from diagnostics import pair_terms, finite
import water
import numpy as np
from flint import arb_mat as M, fmpz_mat, ctx

ctx.prec = 112
ctx.threads = 1
SCALE = 2**34
SHIFT = B(1)/8
C = SHIFT/2
RADIUS = B('1e-10')
EYE3 = M(3, 3, [int(i == j) for i in range(3) for j in range(3)])
EYE6 = M(6, 6, [int(i == j) for i in range(6) for j in range(6)])
OH = B('.9572')
HALF = B('104.52') * B.pi() / 360
AXIAL = OH * HALF.cos()
LATERAL = OH * HALF.sin()
AXES = [M(3, 1, [int(i == j) for j in range(3)]) for i in range(3)]


def constants(key):
    if key == 'T':
        return B('.52'), B('.15'), B(2510400), B('2552.24')
    q, d, temp, sigma = {
        'V': ('.5564', '.1546', '93.2', '3.1589'),
        'I': ('.5897', '.1577', '106.1', '3.1668')
    }[key]
    k = 4 * B(temp) * B('.00831446262')
    return B(q), B(d), k * B(sigma)**12, k * B(sigma)**6


def dot(u, v):
    return (u.transpose() * v)[0, 0]


def unit(v):
    x = dot(v, v)
    require(x > 0, 'degenerate frame')
    return v * x.rsqrt()


def cross(u, v):
    return M(3, 1, [u[j, 0]*v[k, 0]-u[k, 0]*v[j, 0]
                    for j, k in ((1, 2), (2, 0), (0, 1))])


def project(atoms, d):
    """Exact decimal O, unit bisector and difference, rigid H and M arms."""
    coordinates = [M(3, 1, list(map(B, xyz))) for xyz in atoms]
    for i in range(0, len(atoms), 3):
        o, p, q = coordinates[i:i+3]
        u, v = unit(p-o), unit(q-o)
        z, x = unit(u+v), unit(u-v)
        yield o, (M(3, 1), z*AXIAL+x*LATERAL, z*AXIAL-x*LATERAL, z*d)


def site(arm, w, second):
    """Cayley rotation and derivatives by differentiating d*f = N twice."""
    a = arm
    u, v = dot(w, a), dot(w, w)
    d = 1 + v/4
    require(d > 0, 'chart')
    inv = 1/d
    f = (cross(w, a) + (w*u - a*v)*B('.5')) * inv
    p = []
    for k, e in enumerate(AXES):
        nk = cross(e, a) + (e*u + w*a[k, 0])*B('.5') - a*w[k, 0]
        p.append((nk-f*(w[k, 0]/2))*inv)
    jac = M(3, 6, [vec[j, 0] for j in range(3) for vec in AXES+p])
    q = []
    if second:
        for k, e in enumerate(AXES):
            for l, h in enumerate(AXES):
                nkl = (e*a[l, 0] + h*a[k, 0]) * B('.5') - a*int(k == l)
                q.append((nkl - (p[k]*w[l, 0] + p[l]*w[k, 0] +
                                 f*int(k == l))*B('.5'))*inv)
    return a+f, jac, q


def seeds(mols, key):
    """Floating guesses only. No positivity or accuracy is assumed."""
    raw = [water.rigid(m)[0] for m in mols]
    _, g, h = pair_terms(raw, POTS[key])
    a = h + np.tile(np.eye(6), (len(mols), len(mols)))
    x = np.linalg.solve(a, -g)
    l = np.linalg.cholesky(a-np.eye(len(x))*float(SHIFT))
    finite(a, x, l)
    li = fmpz_mat(len(x), len(x), [int(t) for t in np.rint(l*SCALE).ravel()])
    return a, x, li*li.transpose()


def evaluate(ref, params, x, gram=None):
    """With gram, bound every row sum of A - SHIFT*Id - gram/SCALE^2.
    Without gram, bound the penalized energy and gradient at the given point.
    """
    n = len(ref)
    q, _, rep, att = params
    scale = B('1389.3526')*q*q
    second = gram is not None
    widths = [B(0) for _ in x]
    extra = B(0, RADIUS.upper()) if second else B(0)
    y = [a+extra for a in x]
    sums = M(6, 1, [sum(y[j::6]) for j in range(6)])
    energy = dot(sums, sums)/2
    points = []
    blocks = []
    grad = [[M(3, 1) for _ in range(4)] for _ in ref]
    diag = [[M(3, 3) for _ in range(4)] for _ in ref]
    for i, (o, arms) in enumerate(ref):
        t = M(3, 1, y[6*i:6*i+3])
        w = M(3, 1, y[6*i+3:6*i+6])
        mapped = [site(arm, w, second) for arm in arms]
        points.append([o+t+p for p, _, _ in mapped])
        blocks.append([(j, h) for _, j, h in mapped])

    def check(i, j, block):
        # Off-diagonal blocks also contribute their transpose to the other row.
        residual = block + EYE6
        if i == j:
            residual = residual - EYE6*SHIFT
        for a in range(6):
            for b in range(6):
                ia, jb = 6*i+a, 6*j+b
                r = (residual[a, b] - B(gram[ia, jb])/(SCALE*SCALE)).abs_upper()
                widths[ia] += r
                if i != j:
                    widths[jb] += r

    pairs = [(0, 0, None)] + [(a, b, scale*(-2 if a == 3 else 1)*(-2 if b == 3 else 1))
                               for a in range(1, 4) for b in range(1, 4)]
    for i in range(n):
        for j in range(i):
            block = M(6, 6)
            for a, b, coef in pairs:
                v = points[i][a]-points[j][b]
                r2 = dot(v, v)
                require(r2 > 0, 'site collision')
                z = 1/r2
                if a == 0:
                    p, w = rep*z**6, -att*z**3
                    energy += p+w
                    alpha = (-12*p-6*w)*z
                    beta = (168*p+48*w)*z*z
                else:
                    e = coef*r2.rsqrt()
                    energy += e
                    alpha = -e*z
                    beta = 3*e*z*z
                g = v*alpha
                grad[i][a] += g
                grad[j][b] -= g
                if second:
                    k = EYE3*alpha + (v*v.transpose())*beta
                    diag[i][a] += k
                    diag[j][b] += k
                    block -= blocks[i][a][0].transpose() * k * blocks[j][b][0]
            if second:
                check(i, j, block)
    gradient = []
    for i in range(n):
        h = M(6, 6)
        g = sums
        for a, (jac, curvature) in enumerate(blocks[i]):
            g = g + jac.transpose()*grad[i][a]
            if second:
                h += jac.transpose()*diag[i][a]*jac
                for index, r in enumerate(curvature):
                    k, l = divmod(index, 3)
                    h[3+k, 3+l] += dot(grad[i][a], r)
        gradient.extend(g.entries())
        if second:
            check(i, i, h)
    if second:
        require(all(t < C for t in widths), 'insufficient curvature bound')
        return max(t.upper() for t in widths)
    return energy, gradient


def rounded(x):
    # Define the candidate center exactly, with one rounding per component.
    return [B(int(t))/10**18 for t in np.rint(x*1e18)]


def controls():
    """Use a nonzero rotation. Compare to a different form of the Cayley map."""
    a = M(3, 1, [B(t)/5 for t in (2, -3, 1)])
    w = M(3, 1, [B(t)/10 for t in (-2, 3, 4)])
    p, jac, q = site(a, w, True)

    def ref(v):
        # Solve (Id - [v]/2) b = (Id + [v]/2) a for b.
        columns = [cross(v, e) for e in AXES]
        skew = M(3, 3, [col[j, 0]/2 for j in range(3) for col in columns])
        return (EYE3-skew).solve((EYE3+skew)*a)

    def near_zero(y):
        require(all(abs(t) < B('1e-12') for t in y.entries()), 'rotation test')

    near_zero(p - ref(w))
    h = B('1e-7')
    for k, e in enumerate(AXES):
        j = M(3, 1, [jac[t, k+3] for t in range(3)])
        near_zero((ref(w+e*h)-ref(w-e*h))*(1/(2*h))-j)
        for l, f in enumerate(AXES):
            diff = ref(w+(e+f)*h)-ref(w+(e-f)*h)-ref(w-(e-f)*h)+ref(w-(e+f)*h)
            near_zero(diff*(1/(4*h*h))-q[3*k+l])
    # A free molecule has zero interaction energy. Its centered, penalized
    # Hessian is Id. A proposed zero Gram matrix must fail the row bound.
    dummy = [(M(3, 1), (M(3, 1), a, -a, a))]
    x = [B(0)]*6
    params = constants('T')
    try:
        evaluate(dummy, params, x, fmpz_mat(6, 6))
    except ValueError as err:
        require(str(err) == 'insufficient curvature bound', str(err))
    else:
        raise ValueError('bad matrix not detected')
    x[0] = B('1e-5')
    _, g = evaluate(dummy, params, x)
    require(sum(t*t for t in g) > (C*RADIUS)**2, 'bad center not detected')


def certificate(block, expected, contact=False, *, size=150):
    (meta, atoms), = frames(block)
    key = expected['model']
    require(size in (140,150,160) and POTS[key]==meta['model'] and len(atoms)==3*size,
            'model or size')
    require(meta['source']==expected['source'] and meta['core']==expected['core'],expected['row'])
    connected(atoms)
    pos = [list(map(float, atom)) for atom in atoms]
    mols = [pos[i:i+3] for i in range(0, len(pos), 3)]
    params = constants(key)
    ref = list(project(atoms, params[1]))
    a, x, gram = seeds(mols, key)
    _, probe = evaluate(ref, params, rounded(x))
    x -= np.linalg.solve(a, [float(t.mid()) for t in probe])
    finite(x)
    center = rounded(x)
    f, g = evaluate(ref, params, center)
    norm2 = sum(t*t for t in g)
    require(norm2 < (C*RADIUS)**2, 'residual too large')
    move = max(t.abs_upper() for t in center) + RADIUS
    require(move < B('1e-6'), 'shift outside classification check')
    _, core, *_ = verify(atoms, B('1e-6'))
    require(len(core) == int(expected['core']), 'ice label')
    width = evaluate(ref, params, center, gram)
    if contact:
        require((key,expected['row'],expected['source'])==('T','79','D5i-i'),'contact probe')
        # Strong monotonicity in the certified ball gives ||dx|| <= ||g||/C.
        def oxygen(i):
            return ref[i][0]+M(3,1,center[6*i:6*i+3])
        edge = oxygen(25)-oxygen(149)
        radius = (B(2)*norm2).sqrt()/C
        distance = dot(edge,edge).sqrt() + B(0,radius.abs_upper())
        require(B('3.499516946910')<distance<B('3.499516946912'),'distance bracket')
        print('m79 distance 25-149',distance.str(22),file=sys.stderr,flush=True)
    enclosure = (f - norm2.abs_upper()/(2*C)).union(f)
    initial, _ = evaluate(ref, params, [B(0)]*len(x))
    deviation = (enclosure - initial).abs_upper()
    error = (enclosure-B(expected['E'])).abs_upper()
    require(deviation < B('1e-8') and error < B('6e-8'), 'energy')
    return (norm2.abs_upper().sqrt(), move, width, deviation, error), enclosure


def upper(y, digits):
    """Print a decimal upper bound, then verify strict outward rounding."""
    x = y.abs_upper()
    n = str(int((x*10**digits).upper().floor().unique_fmpz())+1)
    s = n[0]+('.'+n[1:] if len(n)>1 else '')+'e'+str(len(n)-1-digits)
    require(B(s) > x, 'decimal bound')
    return s


def compare(intervals, values, gaps):
    """Bound the minimum in each class without breaking approximate ties."""
    for r in gaps:
        if r['through'] not in ('recent', 'variants'):
            continue
        scope = [t for t in values if t['model']==r['model'] and
                 (r['through']=='variants' or t['stage'] in ('old','recent'))]
        require(len(scope)==int(r['count']), 'scope')
        best = []
        for side in 'ui':
            group = [intervals[t['row']] for t in scope
                     if (int(t['core'])>=10)==(side=='i')]
            e = min(t.lower() for t in group).union(min(t.upper() for t in group))
            require(abs(e-B(r['E_'+side])) < B('6e-8'), 'class minimum')
            best.append(e)
        gap = best[1]-best[0]
        require((gap > 0 if r['through']=='recent' else gap < 0) and
                abs(gap-B(r['G'])) < B('6e-7'), 'class gap')
        print('gap', r['model'], r['through'], gap.str(15), file=sys.stderr)


def main():
    ap = argparse.ArgumentParser()
    group = ap.add_mutually_exclusive_group()
    group.add_argument('--all', action='store_true', help='cover all 258 frames')
    group.add_argument('--rows', nargs='+', type=int, help='one-based frame numbers')
    opts = ap.parse_args()
    from bindings import bound, confirm
    archived = bound('m')
    controls()
    gaps = rows('data/gaps.csv')
    values = rows('data/energies.csv')
    blocks = list(xyz(stored('data/frames.xyz')))
    require(len(blocks)==len(values)==258, 'frames')
    primary = {}
    for r in gaps:
        if r['through'] != 'variants':
            continue
        for side in 'iu':
            idx = int(r['row_'+side])
            path = HERE/f"{POTS[r['model']]}-n150-{side}.xyz"
            require(path.read_text(encoding='utf8')==blocks[idx-1], path.name)
            primary[idx] = path
    require(len(primary)==6, 'winner count')
    selected = set(range(1,259)) if opts.all else set(opts.rows or primary)
    require(selected <= set(range(1,259)), 'row range')
    print('row,model,source,core,gradient_upper,shift_upper,row_sum_upper,'
          'relaxation_upper,table_error_upper')
    intervals = {}
    for idx in sorted(selected):
        v = values[idx-1]
        require(str(idx)==v['row'], 'index')
        items, intervals[v['row']] = certificate(blocks[idx-1], v)
        code,block,row,prior = archived[idx-1]
        require(block==blocks[idx-1] and v==row,code)
        print(idx, v['model'], v['source'], v['core'], *confirm(items,prior,code),
              sep=',', flush=True)
    if opts.all:
        compare(intervals, values, gaps)


if __name__ == '__main__':
    main()
