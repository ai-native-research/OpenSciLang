import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stack import *
mp.mp.dps=60
theirs='0.5618072330542514479220371104611549532069145414403140422940985947705292202652616196116785425505757564'
mine='0.5618072330542514577743258'
for l in (theirs, mine):
    print(l[:30], mp.nstr(B_mp('0.96', l, nmax=11, K=26), 15), flush=True)
