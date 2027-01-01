import sys,struct,datetime,math,csv
from math import sin,cos,tan,pi,sqrt,radians as rad
import numpy as np,eccodes as ec,pyproj
st={11069:(42.8894,-79.9237),11664:(42.3087,-79.6467)}
A,B=[st[k][::-1] for k in (11069,11664)]
t0=1538664916;T=5172
data=[]
for h in range(14,18):
 fields=[]
 for name,keys in [('925_UGRD',['u','v']),('925_HGT',['gh']),('surface_PRES',['sp','orog'])]:
  with open(f'{h}_{name}.grb','rb') as fp:
   for key in keys:
    g=ec.codes_grib_new_from_file(fp)
    def val(k):return ec.codes_get(g,k)
    assert [val(k) for k in 'gridType Nx Ny scanningMode DxInMetres DyInMetres radius Latin1InDegrees Latin2InDegrees LoVInDegrees latitudeOfFirstGridPointInDegrees longitudeOfFirstGridPointInDegrees validityDate validityTime step numberOfMissing shortName'.split()]==['lambert',1799,1059,64,3000,3000,6371229,38.5,38.5,262.5,21.138123,237.280472,20181004,h*100,0,0,key]
    if key in ('u','v','gh'):assert val('level')==925 and val('typeOfLevel')=='isobaricInhPa'
    if key in ('u','v'):assert val('uvRelativeToGrid')==1 and val('units')=='m s**-1'
    fields.append(ec.codes_get_values(g).reshape(1059,1799)[710:750,1360:1410].copy())
    ec.codes_release(g)
 data.append(fields)
W=np.array(data)
np.save('nodes.npy',W)
print(sys.version,ec.__version__,np.__version__,pyproj.__version__)
b=rad(38.5);n=sin(b);C=6371229*cos(b)*tan(pi/4+b/2)**n/n
def xy(l,p):
 r=C/tan(pi/4+p/2)**n;g=n*(l+rad(97.5))
 return r*sin(g),-r*cos(g)
ox,oy=xy(rad(-122.719528),rad(21.138123))
e2=1-(1-1/298.257223563)**2
def rhs(t,P,show=False):
 l,p=P;x,y=xy(l,p)
 x=(x-ox)/3000-1360;y=(y-oy)/3000-710;h=(3316+t)/3600
 i,j,k=int(x),int(y),int(h)
 assert 0<=i<49 and 0<=j<39 and 0<=k<3
 def w(t):return [1-t,t]
 u,v,z,ps,o=np.einsum('abcd,a,c,d->b',W[k:k+2,:,j:j+2,i:i+2],w(h-k),w(y-j),w(x-i))
 g=n*(l+rad(97.5));E=u*cos(g)+v*sin(g);N=v*cos(g)-u*sin(g)
 if show:print(t,x+1360,y+710,u,v,E,N,z,ps,o)
 d=1-e2*sin(p)**2
 return np.array([E*sqrt(d)/(6378137*cos(p)),(N-4.1)*d**1.5/(6378137*(1-e2))])
G=pyproj.Geod(ellps='WGS84')
prev=None
for dt in [4,2,1,.5,.25]:
 P=np.radians(A);rows=[A]
 for m in range(int(T/dt)):
  t=m*dt
  a=rhs(t,P);b1=rhs(t+dt/2,P+a*dt/2);c=rhs(t+dt/2,P+b1*dt/2);d=rhs(t+dt,P+c*dt)
  P=P+dt/6*(a+2*b1+2*c+d)
  if dt==1:rows.append(tuple(map(float,np.degrees(P))))
 if dt==1:
  with open('line.csv','w',newline='') as f:csv.writer(f).writerows(rows)
  for s in [0,284,3884,T]:rhs(s,np.radians(rows[s]),True)
 q=tuple(map(float,np.degrees(P)))
 print(dt,q,G.inv(*q,*B)[2],None if prev is None else G.inv(*prev,*q)[2],G.inv(*q,-79.61897826463523,42.3190291718295)[2])
 prev=q
