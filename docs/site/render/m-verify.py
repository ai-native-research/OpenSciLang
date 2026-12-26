# 验证一条记录：同一块原始资料出发，两根铜丝各自沿一串步骤桩走到终点板；终点板上预先嵌好一条容差带（两道铜条之间），两根丝的端点都落在带内
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);import _h
from scene import *
R=random.Random(5)
reset('#1e2022',.3)
st=noise(mat('slate','#2b2d31',rough=.55),2.4,'#1b1c20','#37393e',bump=.2,bscale=30);box((0,0,-.2),(60,40,.4),st)
sand=noise(mat('sand','#b59a74',rough=.85),8,'#8f7553','#cdb48d',bump=.5,bscale=40)
box((-6.6,0,.9),(1.8,2.6,1.8),sand,.08)           # 原始资料：一块石
cu=mat('copper','#c26a3c',metal=1,rough=.28);ni=mat('nickel','#cfd2d6',metal=1,rough=.22)
peg=mat('peg','#c99a4e',metal=1,rough=.3)
# 终点靶板（竖立，斜对镜头）与预先嵌好的容差带：两道铜条之间的象牙色窄带
ply=noise(mat('walnut','#3e2818',rough=.5,coat=.2),2.4,'#2a180d','#4e3220',bump=.08,stretch=(.25,6,1),dist=.6)
th=math.radians(-35);U=np.array([math.cos(th),math.sin(th),0]);Nn=np.array([math.sin(th),-math.cos(th),0])
BC=np.array([6.4,1.0,0]);ZB=1.45;E=.6
box(tuple(BC+[0,0,1.4]),(3.0,.22,2.8),ply,.04,(0,0,th));box(tuple(BC+[0,0,.06]),(3.4,1.4,.12),ply,.03,(0,0,th))
band=noise(mat('band','#efe8d6',rough=.55,sss=.1),30,'#e2d9c2','#f7f2e6',bump=.05)
box(tuple(BC+Nn*.115+[0,0,ZB]),(2.6,.01,E),band,0,(0,0,th))
for s_ in(-1,1):box(tuple(BC+Nn*.14+[0,0,ZB+s_*(E/2+.05)]),(2.8,.07,.1),peg,.01,(0,0,th))
def face(u,z):return tuple(BC+U*u+Nn*.12+[0,0,z])
# 步骤桩：两条路线各 6 根，几乎平行
steps=np.linspace(-4.6,3.6,6)
def path(dy,jit,end):
    pts=[(-5.65,dy*.5,1.1)]
    for i,x in enumerate(steps):
        y=dy+ (.9 if i%2 else -.9)*.55 + R.uniform(-jit,jit)
        cyl((x,y,.45),.07,.9,peg,v=24);pts.append((x,y,.85))
    e=face(*end);f=np.array(e)+Nn*1.1;pts.append(tuple(f));pts.append(e)
    return pts
A=path(-.75,.05,(-.55,ZB-.12));B=path(.75,.05,(.35,ZB+.1))
def wire(P,m):
    L=[]
    for a,b in zip(P[:-1],P[1:]):
        for t in np.linspace(0,1,10,endpoint=False):
            p=np.array(a)*(1-t)+np.array(b)*t;p[2]+=.12*math.sin(math.pi*t)*0;L.append(tuple(p))
    L.append(P[-1]);curve(L,.035,m)
wire(A,cu);wire(B,ni)
for P,m in((A,cu),(B,ni)):
    e=P[-1];sphere(e,.085,m)
spot((0,-8,10),tuple(BC+[0,0,ZB]),4200,9,.4,'#ffe3b8',.08)
area((-12,-9,12),(0,0,1),1900,4,'#fff0dc');area((10,10,8),(0,0,1),450,12,'#a9c0ff');area((2,-14,5),(0,0,1),250,10)
cam((-1.2,-16.5,7.8),(.0,.4,1.1),36,7,(3,0,1))
render('m-verify',exp=.75)
