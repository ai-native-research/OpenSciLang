from PIL import Image
from fixed import cosine
from itertools import permutations
from math import fsum,factorial
import csv

def profiles(page):
 im=Image.open(page+'.jpg').convert('RGB')
 assert im.width==800
 if page.endswith('v'):im=im.transpose(Image.Transpose.FLIP_LEFT_RIGHT)
 lum=im.convert('L').load()
 out={}
 for x,end in [(0,15),(35,65),(60,75)]:
  detail=out[x,'detail']=[0.0]*100
  low=out[x,1]=[0]*100
  high=out[x,20]=[0]*100
  for y in range(im.height):
   k=100*y//im.height
   detail[k]+=sum(abs(lum[i,y]-lum[i-1,y]) for i in range(x+1,end))/(end-x-1)
   for i in range(x,end):
    r,g,b=im.getpixel((i,y))
    d=max(g,b)-r
    low[k]+=d>=1
    high[k]+=d>=20
 return out

def main():
 l=[profiles(str(i)+'v') for i in range(75,84)]
 r=[profiles(str(i)+'r') for i in range(76,85)]
 with open('spill.csv','w',newline='') as out,open('spill_stats.csv','w',newline='') as sout:
  w=csv.writer(out)
  w.writerow(['threshold','start','left','right','left_to_right','right_to_left','sum'])
  s=csv.writer(sout)
  s.writerow(['threshold','start','n','sum','null_mean','greater','equal','upper','total'])
  for t in (1,20,'detail'):
   for x in (0,60):
    m={}
    for i,a in enumerate(l):
     for j,b in enumerate(r):
      u=cosine(a[x,t],b[35,t])
      v=cosine(b[x,t],a[35,t])
      m[i,j]=u+v
      w.writerow([t,x,str(i+75)+'v',str(j+76)+'r',u,v,u+v])
    print(t,x,'contributions',[round(m[i,i],4) for i in range(9)])
    for n in (9,8):
     ids=[i for i in range(9) if n==9 or i!=4]
     actual=fsum(m[i,i] for i in ids)
     mean=fsum(m[i,j] for i in ids for j in ids)/n
     greater=equal=0
     for perm in permutations(ids):
      d=fsum(m[k] for k in zip(ids,perm))-actual
      greater+=d>1e-12
      equal+=abs(d)<=1e-12
     row=[t,x,n,actual,mean,greater,equal,greater+equal,factorial(n)]
     s.writerow(row)
     print(*row)
if __name__=='__main__':main()

