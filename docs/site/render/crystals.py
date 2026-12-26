# 晶体：精确坐标的玻璃球、悬停的关键瞬间
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);import _h
from scene import *
reset('#8d8378',.35)
st=noise(mat('stone','#4a4a4c',rough=.55),3,'#2c2d30','#5b5a5a',bump=.25,bscale=40)
wall=mat('w','#a2968a',rough=.9)
box((0,0,-.3),(40,14,.6),st,.05);box((0,9,5),(60,.2,30),wall)
G={k:mat(k,c,rough=.03,trans=.93,ior=1.45) for k,c in dict(A='#5a9bf0',B='#ffbe5c',C='#2fbf72').items()}
S={'A':(0,0),'B':(1,1/3**.5),'C':(-1,-1/3**.5)};dz=2*(2/3)**.5
base={k:sphere((0,0,-50),.995,G[k],64) for k in G}
a0=math.radians(17)
for cx,seq in((-3.6,'ABA'),(3.6,'ABC')):
    for i,k in enumerate(seq):
        for j in range(7):
            x,y=(0,0) if j==0 else (2*math.cos((j-1)*math.pi/3),2*math.sin((j-1)*math.pi/3))
            x+=S[k][0];y+=S[k][1];X=x*math.cos(a0)-y*math.sin(a0);Y=x*math.sin(a0)+y*math.cos(a0)
            inst(base[k],(cx+X,Y,1+i*dz+(1.7 if i==2 else 0)))
area((-9,-5,13),(0,0,2),2600,3.5,'#fff1de');area((3,7.5,7),(0,0,3),900,6,'#ffffff');area((5,-14,3.5),(0,0,1),700,5,'#cfe0ff')
cam((0,-24,8.6),(0,0,3.45),58,4,(0,-2,3.5))
render('crystals',exp=.35,caustic=True)
