import sys,csv
from pathlib import Path

from imaging import maps,corr
from imaging import Y,D
from PIL import Image
import numpy as np
blocks=[(q,8*q+a,8*q+a+4) for q in range(4) for a in (2,4) if 8*q+a!=12]
faces=[str(i)+s for q,a,b in blocks for r in (a,b) for i,s in [(r,'r'),(r-1,'v')]]
assert len(set(f[:-1] for f in faces))==len(faces)==28
def path(s,f):return Y/(f+'.jpg') if s=='Y' else D/('f'+f+'.png')
for s in 'YD':
 print(s,'absent',[f for n in range(1,33) for side in 'rv' if not path(s,f:=str(n)+side).exists()])
 print('orientation',set(Image.open(path(s,f)).getexif().get(274) for f in faces))
m={s:np.array([maps(path(s,f)) for f in faces]) for s in 'YD'}
for s,x in m.items():print(s,'missing',np.isnan(x).sum(axis=(0,2,3)))
shared=np.isfinite(list(m.values())).all(axis=(0,2))
print('excluded',(~shared).sum(),'min support',shared.sum((1,2)).min())
for k in [0,2]:
 d=m['D'][:,k]
 c=np.array([[-corr(x,t) for x,t in zip(m['Y'][:,k],z)] for z in (d,d[:,:,::-1],d[:,::-1,:],d[:,::-1,::-1])])
 print(k,np.nanmedian(c,axis=1),np.bincount(np.argmax(c,axis=0)),np.isfinite(c).sum())
rows=[]
for mix in ['YY','DY','YD','DD']:
 g,l=mix
 green=m[g][:,0,:,::-1]
 light=np.where(shared,m[l][:,2],np.nan)
 def score(i,j):
  return (corr(green[i],light[j])+corr(green[j],light[i]))/2
 for row in csv.DictReader(open('block_blocks.csv')):
  if row['mode']=='horizontal' and row['sources']==mix:
   for u,v in [(1,1),(2,2),(1,2),(2,1)]:
    r,w=row[f'r{u}']+'r',row[f'v{v}']+'v'
    if r in faces and w in faces:
     assert abs(score(faces.index(r),faces.index(w))-float(row[f's{u}{v}']))<1e-12
 ds=[]
 for i,(q,a,b) in enumerate(blocks):
  j=4*i
  x,y,z,w=[score(j+r,j+v) for r,v in [(0,1),(2,3),(0,3),(2,1)]]
  delta=(x+y)-(z+w)
  assert np.isfinite(delta)
  ds.append(delta)
  rows.append([mix,q+1,a,b,a-1,b-1,x,y,z,w,delta])
 print(mix,sum(np.array(ds)>0),np.mean(ds),np.round(ds,6))
with open('checks.csv','w',newline='') as f:
 out=csv.writer(f)
 out.writerow('mix quire r1 r2 v1 v2 s11 s22 s12 s21 delta'.split())
 out.writerows(rows)

