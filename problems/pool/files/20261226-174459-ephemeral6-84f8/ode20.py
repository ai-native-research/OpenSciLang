import math, sys
from scipy.integrate import solve_ivp
sys.stdout.reconfigure(encoding='utf-8')
def per(alpha, w0sq, A=1.0):
    f = lambda t, y: [y[1], -w0sq*y[0] - y[0]*abs(y[0])**(alpha-1)]
    ev = lambda t, y: y[0]; ev.terminal = True; ev.direction = -1
    s = solve_ivp(f, [0, 100], [A, 0.0], events=ev, rtol=1e-12, atol=1e-14, method='DOP853')
    return 4*s.t_events[0][0]
T4 = {4: [7.92930, 7.36451, 5.91625, 4.92450, 2.64853, 1.92731], 2: [6.86579, 6.48893, 5.43191, 4.63391, 2.59943, 1.90771]}
for a, row in T4.items():
    print('α', a, '式(20)数值周期', [round(per(a, w), 5) for w in [0, 0.1, 0.5, 1, 5, 10]], '表4', row)
