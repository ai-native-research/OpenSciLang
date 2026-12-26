"""Render a synthetic square SS-PFM phase loop with known coercive voltages into a copy of the
Figure 1 bitmap (panel (i) plot area blanked), so coercive.py can be tested end to end.
Usage: python -I synth.py FIG1.png OUT.png VC_PLUS VC_MINUS"""
import sys, numpy as np
from PIL import Image
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from coercive import X0,X1,Y0,Y1,PXV,X_ZERO,PXD,Y_ZERO
src,out,vp,vm=sys.argv[1],sys.argv[2],float(sys.argv[3]),float(sys.argv[4])
a=np.array(Image.open(src).convert('RGB'))
a[Y0+2:Y1-2,X0+2:X1-2]=255
def sq(v,p):
    x=int(round(X_ZERO+v*PXV)); y=int(round(Y_ZERO-p*PXD)); a[y-3:y+3,x-3:x+3]=(254,0,0)
step=0.8
lo,hi=-155.0,15.0
# up sweep on -10..10 starting on low branch, offset grid as in the paper (interleaved branches)
for v in np.arange(-10,10.01,step): sq(v, hi if v>vp else lo)
for v in np.arange(10-step/2,-10,-step): sq(v, lo if v<vm else hi)
Image.fromarray(a).save(out)
