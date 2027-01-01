import flint,csv,numpy as np
from flint import arb as R
flint.ctx.prec=128
print(flint.__version__)
W=np.load('nodes.npy')
D=R.pi()/180
b=D*R('38.5');n=b.sin();L=D*R('97.5')
C=6371229*b.cos()*(45*D+b/2).tan()**n/n
def grid(l,p):
 r=C/(45*D+p/2).tan()**n;g=n*(l+L)
 return r*g.sin(),-r*g.cos()
ox,oy=grid(D*R('-122.719528'),D*R('21.138123'))
e=1-(1-1/R('298.257223563'))**2
def metric(p):
 d=1-e*p.sin()**2
 return 6378137*p.cos()/d.sqrt(),6378137*(1-e)/(d*d.sqrt())
def indices(x):
 return range(int(x.lower().floor().unique_fmpz()),1+int(x.upper().floor().unique_fmpz()))
def mix(a,b,x):return a+(b-a)*x
def field(l,p,s,sub=0,count=1):
 x,y=grid(l,p);x=(x-ox)/3000-1360;y=(y-oy)/3000-710
 k=(3316+s)//3600
 h=(3316+s+(sub+R(0).union(1))/count)/3600-k
 out=None
 for i in indices(x):
  for j in indices(y):
   assert 0<=i<49 and 0<=j<39 and 0<=k<3
   def slab(t):
    def row(r):return mix(R(float(W[t,m,r,i])),R(float(W[t,m,r,i+1])),x-i)
    return mix(row(j),row(j+1),y-j)
   z=[]
   for m in range(5):
    if count==1:z.append(mix(slab(k),slab(k+1),h))
    else:
     def node(r,c):return mix(R(float(W[k,m,r,c])),R(float(W[k+1,m,r,c])),h)
     a,b,c,d=node(j,i),node(j,i+1),node(j+1,i),node(j+1,i+1)
     z.append(a+(b-a)*(x-i)+(c-a)*(y-j)+(a-b-c+d)*(x-i)*(y-j))
   out=z if out is None else [a.union(b) for a,b in zip(out,z)]
 return out
rows=list(csv.reader(open('line.csv')))
assert rows[0]==['-79.9237','42.8894'] and len(rows)==5173
points=[(D*R(l),D*R(p)) for l,p in rows]
