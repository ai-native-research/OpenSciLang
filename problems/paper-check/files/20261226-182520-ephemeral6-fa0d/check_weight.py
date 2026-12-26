"""Diagonal coefficient of the resolution of identity, Giesel & Vetter Universe 7 (2021) 442, p.19-20.
After the Bohr-mean angular integral the paper's own expression (p.19, 4th display) is
  c_n = int_0^inf drho rho^(2 mu n + 1) exp(-rho^(2 mu)) W(rho^2) / n!
and the resolution of identity requires c_n = 1 for all n.
Paper's weight (p.20, first display): W(rho^2) = (2/mu) (rho^2)^((mu-1)/mu).
Candidate corrected weight from dy = mu x^(mu-1) dx:  W(rho^2) = 2 mu (rho^2)^(mu-1).
Run: python check_weight.py   (needs mpmath)
"""
import mpmath as mp
mp.mp.dps = 30

def c(n, mu, W):
    f = lambda r: r ** (2 * mu * n + 1) * mp.e ** (-r ** (2 * mu)) * W(r * r, mu) / mp.factorial(n)
    return mp.quad(f, [0, 1, 5, 20, 100, mp.inf])

paper = lambda x, mu: 2 / mu * x ** ((mu - 1) / mu)
fixed = lambda x, mu: 2 * mu * x ** (mu - 1)
wrong_inj = lambda x, mu: 2 * x ** (mu - 1)          # injected error: drop factor mu
for mu in [mp.mpf(1), mp.mpf("0.75"), mp.mpf("0.5"), mp.mpf("0.3")]:
    for name, W in [("paper", paper), ("2mu x^(mu-1)", fixed), ("inject 2x^(mu-1)", wrong_inj)]:
        print(f"mu={float(mu):.2f} {name:18s}", [mp.nstr(c(n, mu, W), 10) for n in range(5)])
# closed form with the paper's weight: c_n = Gamma(n + (2mu-1)/mu^2) / (mu^2 n!)  (diverges at n=0 if mu<=1/2)
for mu in [mp.mpf("0.75"), mp.mpf("0.5")]:
    a = (2 * mu - 1) / mu ** 2
    print(f"closed form paper weight mu={float(mu)}:",
          [("inf" if (n == 0 and a <= 0) else mp.nstr(mp.gamma(n + a) / (mu ** 2 * mp.factorial(n)), 10)) for n in range(5)])
