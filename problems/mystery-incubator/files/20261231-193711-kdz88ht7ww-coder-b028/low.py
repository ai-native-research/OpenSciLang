from pathlib import Path
import sys,struct,hashlib,datetime

import numpy as np, eccodes as e, pyproj as p
st={11069:(42.8894,-79.9237),11664:(42.3087,-79.6467)}
P=p.Proj(proj='lcc',R=6371229,lat_0=38.5,lat_1=38.5,lon_0=-97.5)
O=np.array(P(237.280472,21.138123))
A,B=[np.array(P(*st[i][::-1]))-O for i in (11069,11664)]
I,J=np.floor(A/3000).astype(int)-65
print(A,B,B-A,I,J)
with open('field.dat','wb') as out:
 np.array([A,B]).__sub__(np.array([I,J])*3000).tofile(out)
 w=[]
 for h in range(14,18):
  for z in [10,80]:
   f=Path(f'{h}_{z}.grb')
   print(f,hashlib.sha256(f.read_bytes()).hexdigest())
   with f.open('rb') as file:
    for c in 'uv':
     g=e.codes_grib_new_from_file(file)
     keys='Nx Ny DxInMetres DyInMetres latitudeOfFirstGridPointInDegrees longitudeOfFirstGridPointInDegrees LoVInDegrees Latin1InDegrees Latin2InDegrees radius scanningMode uvRelativeToGrid level dataDate dataTime step'.split()
     assert [e.codes_get(g,k) for k in keys]==[1799,1059,3000,3000,21.138123,237.280472,262.5,38.5,38.5,6371229,64,1,z,20181004,h*100,0]
     assert e.codes_get(g,'shortName').endswith(c) and e.codes_get(g,'numberOfMissing')==0
     w.append(e.codes_get_values(g).reshape(1059,1799)[J:J+132,I:I+132])
     e.codes_release(g)
 w=np.array(w).reshape(4,2,2,132,132).transpose(0,1,3,4,2).copy()
 print('max',np.linalg.norm(w,axis=-1).max())
 w.tofile(out)

assert (I,J)==(1310,672)
assert np.all(w*2**20==np.rint(w*2**20))
np.rint(w*10000).astype('<i4').tofile('wind.bin')
