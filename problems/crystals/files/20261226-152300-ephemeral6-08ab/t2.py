import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stack import *
mp.mp.dps=40
for l in ['0.561807','0.561808','0.561807233054251','0.561807233054252']:
    print(l, mp.nstr(B_mp('0.96',l,nmax=8,K=24),12))
# convergence control: more terms
print('nmax10 K30', mp.nstr(B_mp('0.96','0.561807233054251',nmax=10,K=30),12))
f=lambda l: B_mp('0.96',l,nmax=8,K=24)
r=mp.findroot(f, mp.mpf('0.5618072'))
print('root', mp.nstr(r,25))
