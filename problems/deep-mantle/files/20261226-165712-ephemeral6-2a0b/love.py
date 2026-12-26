"""Static elastic degree-n body-tide Love numbers of a spherically symmetric,
self-gravitating, hydrostatically prestressed Earth (written for this record).

Variables (geodesy sign: force per unit mass = +grad P, g>0 downward):
 y1=U, y2=R=sigma_rr, y3=V, y4=S, y5=P (incremental potential incl. tide),
 y6 = dP/dr - 4 pi G rho U.
Solid equations derived with sympy (derive.py) from
 div tau - grad(rho g U) + g div(rho u) rhat + rho grad P = 0,
 lap P = 4 pi G div(rho u).
Fluid outer core: static Saito (1974)-type treatment (exact for a neutrally stratified core),
 P'' + 2P'/r - L P/r^2 = 4 pi G rho' P / g ; at fluid boundaries R = rho_f (g U_b - P), S = 0,
 U_b free, y6 = P'_f - 4 pi G rho_f U_b continuous.
Surface: R=S=0, y6 + (n+1) y5/a = (2n+1)/a  (external tide W=(r/a)^n).
Love numbers: h = g(a) U(a), k = P(a) - 1, l = g(a) V(a).
"""
import numpy as np
from scipy.integrate import solve_ivp
G_SI = 6.6723e-11
A = 6371.0e3
# non-dimensional units: length a, density RHO0, G = 1 (time unit 1/sqrt(G RHO0))
RHO0 = 5515.0
V0 = A*np.sqrt(G_SI*RHO0)
G = 1.0

# isotropic PREM (Dziewonski & Anderson 1981, Table 1); coefficients in x=r/a; rho g/cm3, v km/s
# ocean (6368-6371 km) replaced by upper-crust values (common practice for body-tide Love numbers)
PREM = [  # r_lo, r_hi (km), rho, vp, vs polynomial coefficients (ascending powers of x)
 (0.0,    1221.5, [13.0885,0,-8.8381],            [11.2622,0,-6.3640],               [3.6678,0,-4.4475]),
 (1221.5, 3480.0, [12.5815,-1.2638,-3.6426,-5.5281],[11.0487,-4.0362,4.8023,-13.5732],[0.0]),
 (3480.0, 3630.0, [7.9565,-6.4761,5.5283,-3.0807], [15.3891,-5.3181,5.5242,-2.5514], [6.9254,1.4672,-2.0834,0.9783]),
 (3630.0, 5600.0, [7.9565,-6.4761,5.5283,-3.0807], [24.9520,-40.4673,51.4832,-26.6419],[11.1671,-13.7818,17.4575,-9.2777]),
 (5600.0, 5701.0, [7.9565,-6.4761,5.5283,-3.0807], [29.2766,-23.6027,5.5242,-2.5514], [22.3459,-17.2473,-2.0834,0.9783]),
 (5701.0, 5771.0, [5.3197,-1.4836],                [19.0957,-9.8672],                 [9.9839,-4.9324]),
 (5771.0, 5971.0, [11.2494,-8.0298],               [39.7027,-32.6166],                [22.3512,-18.5856]),
 (5971.0, 6151.0, [7.1089,-3.8045],                [20.3926,-12.2569],                [8.9496,-4.4597]),
 (6151.0, 6346.6, [2.6910,0.6924],                 [4.1875,3.9382],                   [2.1519,2.3481]),
 (6346.6, 6356.0, [2.9],                           [6.8],                             [3.9]),
 (6356.0, 6371.0, [2.6],                           [5.8],                             [3.2]),
]

class Model:
    """Piecewise-polynomial model; optional density factors (1+eps) on radial windows,
    velocities fixed (so lambda, mu scale with rho)."""
    def __init__(self, regions, a=None, pert=(), fluid_tol=1e-12, moduli_fixed=False):
        """pert radii in metres"""
        self.a = 1.0
        pert = [(r1/A, r2/A, e) for (r1, r2, e) in pert]
        cuts = set([r[0]*1e3/A for r in regions] + [regions[-1][1]*1e3/A])
        for (r1, r2, e) in pert:
            cuts.update([r1, r2])
        cuts = sorted(cuts)
        self.segs = []  # (r_lo, r_hi, rho_coef(SI in x), vp, vs, factor, fluid)
        for lo, hi in zip(cuts[:-1], cuts[1:]):
            mid = 0.5*(lo+hi)
            reg = [r for r in regions if r[0]*1e3/A <= mid < r[1]*1e3/A][0]
            f = 1.0
            for (r1, r2, e) in pert:
                if r1 <= mid < r2: f *= (1+e)
            vs = np.array(reg[4])
            vf = f**-0.5 if moduli_fixed else 1.0   # moduli_fixed: lambda, mu unchanged by the density factor
            self.segs.append(dict(lo=lo, hi=hi, rho=np.array(reg[2])*1e3/RHO0*f, vp=np.array(reg[3])*1e3/V0*vf,
                                  vs=vs*1e3/V0*vf, fluid=bool(np.all(np.abs(vs) < fluid_tol))))
        # mass below each segment base (exact polynomial integration of rho r^2)
        m = 0.0
        for s in self.segs:
            s['m0'] = m
            m += self._mass(s, s['hi'])
        self.M = m
    def _mass(self, s, r):
        # 4 pi int_lo^r rho(x) r^2 dr, rho = sum c_k x^k, r = a x
        a = self.a; tot = 0.0
        for k, c in enumerate(s['rho']):
            tot += c * a**3 * ((r/a)**(k+3) - (s['lo']/a)**(k+3)) / (k+3)
        return 4*np.pi*tot
    def props(self, s, r):
        x = r/self.a
        rho = np.polyval(s['rho'][::-1], x)
        drho = np.polyval(np.polyder(s['rho'][::-1]), x)/self.a if len(s['rho']) > 1 else 0.0
        vp = np.polyval(s['vp'][::-1], x); vs = np.polyval(s['vs'][::-1], x)
        mu = rho*vs*vs; lam = rho*vp*vp - 2*mu
        g = G*(s['m0'] + self._mass(s, r))/r**2 if r > 0 else 0.0
        return rho, drho, lam, mu, g

def solid_rhs(model, s, n):
    L = n*(n+1)
    def f(r, Y):
        rho, drho, lam, mu, g = model.props(s, r)
        beta = lam+2*mu; gam = mu*(3*lam+2*mu)/beta
        y1, y2, y3, y4, y5, y6 = Y.reshape(6, -1)
        d1 = (-2*lam*y1 + r*y2 + L*lam*y3)/(r*beta)
        d2 = (-4*rho*g/r + 4*gam/r**2)*y1 - 4*mu/(beta*r)*y2 + L*(rho*g/r - 2*gam/r**2)*y3 + L/r*y4 - rho*y6
        d3 = -y1/r + y3/r + y4/mu
        d4 = (rho*g/r - 2*gam/r**2)*y1 - lam/(beta*r)*y2 + (4*L*mu*(lam+mu)/beta - 2*mu)/r**2*y3 - 3/r*y4 - rho/r*y5
        d5 = y6 + 4*np.pi*G*rho*y1
        d6 = -2/r*y6 + L/r**2*y5 - 4*np.pi*G*rho*L/r*y3
        return np.concatenate([d1, d2, d3, d4, d5, d6])
    return f

def fluid_rhs(model, s, n):
    L = n*(n+1)
    def f(r, Y):
        rho, drho, lam, mu, g = model.props(s, r)
        P, dP = Y
        return [dP, -2*dP/r + L*P/r**2 + 4*np.pi*G*drho*P/g]
    return f

TOL = dict(rtol=1e-11, atol=1e-14, method='DOP853')

def integ_solid(model, s, n, Y0, r0=None):
    lo = s['lo'] if r0 is None else r0
    sol = solve_ivp(solid_rhs(model, s, n), (lo, s['hi']), Y0.ravel(), **TOL)
    assert sol.success, sol.message
    return sol.y[:, -1].reshape(6, -1)

def love(model, n=2, r0=1.0e3/A, return_y=False, wrong_bc=False):
    """wrong_bc=True reproduces the first (wrong) version: y6 at fluid boundaries built with U=P/g
    instead of the actual boundary displacement (kept only as a negative control)."""
    segs = model.segs
    L = n*(n+1)
    # start in centre (solid assumed)
    s = segs[0]
    rho, drho, lam, mu, g = model.props(s, r0)
    r = r0
    v1 = [n*r**(n-1), 2*mu*n*(n-1)*r**(n-2), r**(n-1), 2*mu*(n-1)*r**(n-2), 0.0, -4*np.pi*G*rho*n*r**(n-1)]
    v2 = [r**(n+1), (lam*(n+3)+2*mu*(n+1))*r**n, 0.0, mu*r**n, 0.0, -4*np.pi*G*rho*r**(n+1)]
    v3 = [0, 0, 0, 0, r**n, n*r**(n-1)]
    Y = np.array([v1, v2, v3]).T
    Y = integ_solid(model, s, n, Y, r0)
    state = 'solid'; i = 1
    while i < len(segs):
        s = segs[i]
        if s['fluid'] and state == 'solid':
            # solid -> fluid boundary (ICB): S=0, R = rho_f (g U - P)
            rb = s['lo']; rho_f, drho_f, _, _, g = model.props(s, rb)
            M = np.vstack([Y[3], Y[1] - rho_f*(g*Y[0] - Y[4])])
            c = np.linalg.svd(M)[2][-1]
            y = Y @ c
            P = y[4]; dP = y[5] + 4*np.pi*G*rho_f*(P/g if wrong_bc else y[0])   # P' (fluid side) from y6 continuity with actual U_b
            Z = np.array([P, dP]); state = 'fluid'
        if s['fluid']:
            sol = solve_ivp(fluid_rhs(model, s, n), (s['lo'], s['hi']), Z, **TOL)
            Z = sol.y[:, -1]
            i += 1
            continue
        if state == 'fluid':
            # fluid -> solid (CMB)
            rb = s['lo']; rho_f, drho_f, _, _, g = model.props(segs[i-1], rb)
            P, dP = Z
            # U_b free: y6 = P'_f - 4 pi G rho_f U_b ; R = rho_f (g U_b - P)
            Y = np.array([[1, rho_f*g, 0, 0, 0, -4*np.pi*G*rho_f], [0, 0, 1, 0, 0, 0], [0, -rho_f*P, 0, 0, P, dP]], float).T
            if wrong_bc:
                Y = np.array([[1, rho_f*g, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0], [0, -rho_f*P, 0, 0, P, dP - 4*np.pi*G*rho_f*P/g]], float).T
            state = 'solid'
            if return_y: model.cmb_basis = Y.copy()
        Y = integ_solid(model, s, n, Y)
        i += 1
    a = model.a
    B = np.vstack([Y[1], Y[3], Y[5] + (n+1)/a*Y[4]])
    c = np.linalg.solve(B, [0, 0, (2*n+1)/a])
    y = Y @ c
    gs = G*model.M/a**2
    return dict(h=gs*y[0], k=y[4]-1, l=gs*y[2], g=gs)

def homog(rho, vp, vs, a=A):
    return [(0.0, a/1e3, [rho], [vp], [vs])]

PREM_OCEAN = PREM[:-1] + [(6356.0, 6368.0, [2.6], [5.8], [3.2]), (6368.0, 6371.0, [1.02], [1.45], [0.0])]

def fluid_love(model, n=2, r0=1.0e3/A):
    """Fully fluid (secular) Love number: Clairaut/Saito equation through all layers,
    P'' + 2P'/r - L P/r^2 = 4 pi G rho' P/g, U = P/g, jump P' += 4 pi G [rho] P/g."""
    L = n*(n+1)
    Z = np.array([r0**n, n*r0**(n-1)])
    prev = None
    for s in model.segs:
        rho, drho, lam, mu, g = model.props(s, s['lo'] if s['lo'] > 0 else r0)
        if prev is not None:
            Z[1] += 4*np.pi*G*(rho - prev)*Z[0]/g
        lo = s['lo'] if s['lo'] > 0 else r0
        sol = solve_ivp(fluid_rhs(model, s, n), (lo, s['hi']), Z, **TOL)
        Z = sol.y[:, -1].copy()
        prev = model.props(s, s['hi'])[0]
    rho, drho, lam, mu, g = model.props(model.segs[-1], 1.0)
    P, dP = Z
    y6 = dP - 4*np.pi*G*rho*P/g
    c = (2*n+1)/(y6 + (n+1)*P)
    return c*P - 1
