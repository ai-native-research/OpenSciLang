"""Digitize SS-PFM phase loop markers and estimate coercive voltages.
Usage: python -I coercive.py IMAGE   (IMAGE = Figure 1 bitmap, or a synthetic test image)
Calibration (pixel coordinates in the 1520x1163 Figure 1 bitmap of doi:10.3390/mi15111352):
  x ticks -10 V, 0 V, +10 V at x = 1012.5, 1159.5, 1307 ; phase ticks +40..-240 deg at y = 812..1046 (step 40 deg)."""
import sys, numpy as np
from PIL import Image
from scipy import ndimage as nd
X0,X1,Y0,Y1=976,1344,784,1055
PXV=(1307-1012.5)/20; X_ZERO=1159.5
PXD=(1046-812)/7/40; Y_ZERO=845
V=lambda x:(x-X_ZERO)/PXV
P=lambda y:(Y_ZERO-y)/PXD
def markers(path):
    """Return marker blobs as (V_first_center, V_last_center, phase, area).
    Overlapping markers merge into one blob, so the first/last marker centres are taken
    half a marker width inside the blob's left/right edges instead of using the centroid."""
    a=np.array(Image.open(path).convert('RGB')).astype(int)[Y0:Y1,X0:X1]
    red=(a[:,:,0]>180)&(a[:,:,1]<90)&(a[:,:,2]<90)
    op=nd.binary_opening(red,structure=np.ones((5,5)))
    lab,n=nd.label(op); out=[]
    for i,sl in enumerate(nd.find_objects(lab),1):
        cy,cx=nd.center_of_mass(op,lab,i)
        h=(sl[0].stop-sl[0].start)/2.0
        out.append((V(sl[1].start+h-0.5+X0),V(sl[1].stop-h-0.5+X0),P(cy+Y0),int((lab==i).sum())))
    return sorted(out)
def coercive(pts,mid=-70.0):
    """Split blobs at the mid-phase level. Positive switching lies between the right-most
    low-phase marker and the next high-phase marker to its right; negative switching between
    the left-most high-phase marker and the previous low-phase marker to its left."""
    lo=[b for b in pts if b[2]<mid]; hi=[b for b in pts if b[2]>=mid]
    a=max(b[1] for b in lo); bb=min(b[0] for b in hi if b[1]>a)
    d=min(b[0] for b in hi); c=max(b[1] for b in lo if b[0]<d)
    return (a,bb),(c,d)
if __name__=='__main__':
    pts=markers(sys.argv[1])
    for v0,v1,p,s in pts: print(f'{v0:7.2f}..{v1:6.2f} V {p:8.1f} deg area {s}')
    (a,b),(c,d)=coercive(pts)
    print(f'positive switching between {a:.2f} and {b:.2f} V -> Vc+ ~ {(a+b)/2:.2f} V')
    print(f'negative switching between {c:.2f} and {d:.2f} V -> Vc- ~ {(c+d)/2:.2f} V')
    print(f'lower bounds: no switching up to +{a:.2f} V (up sweep) and down to {d:.2f} V (down sweep)')
    print(f'half width {((a+b)/2-(c+d)/2)/2:.2f} V, imprint {((a+b)/2+(c+d)/2)/2:.2f} V')
