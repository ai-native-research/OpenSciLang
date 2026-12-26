# 湍流强度上限：一段沿轴剖开的玻璃圆管，管内是被定格的流动条纹；条纹越靠近管壁越密、越抖（示意纹理，不是模拟数据）
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);import _h
from scene import *
from mathutils import noise as N
R=np.random.default_rng(3)
reset('#14181e',.35)
st=noise(mat('slate','#24272c',rough=.5),2.2,'#17191d','#30343a',bump=.22,bscale=34);box((0,0,-.3),(60,40,.6),st)
gl=mat('glass','#e8f2ff',rough=.02,trans=1,ior=1.47)
Rr,Lp=2.2,10;th=.12
# 半圆管壳（下半，开口朝上，便于看到剖面）
seg=96;V=[];F=[]
for k,rr in enumerate((Rr,Rr+th)):
    for j in range(2):
        x=-Lp/2+j*Lp
        for i in range(seg+1):a=2*math.pi*i/seg;V.append((x,rr*math.cos(a),rr*math.sin(a)+Rr+th))
n=seg+1
def q(k,j,i):return k*2*n+j*n+i
for k in range(2):
    for i in range(seg):F.append((q(k,0,i),q(k,0,i+1),q(k,1,i+1),q(k,1,i)))
for j in range(2):
    for i in range(seg):F.append((q(0,j,i),q(0,j,i+1),q(1,j,i+1),q(1,j,i)))
for j in range(2):F+= [(q(0,j,0),q(1,j,0),q(1,1-j,0),q(0,1-j,0))] if False else []
smooth(mesh(V,F,gl))
# 条纹：沿轴向的细丝，半径 r 处的数量按 1/(1-r/R) 增加，抖动幅度在壁附近最大
st_m=mat('streak','#9fd6ff',rough=.3,emit=.25,emitcol='#6cc4ff');st_h=mat('streak2','#fff1d6',rough=.3,emit=.9,emitcol='#ffd9a0')
lines=[];hot=[];ends=[]
for m in range(380):
    u=R.random();r=Rr*(1-.97*u**6)      # 靠近壁的半径多
    if r>Rr*.985:r=Rr*.985
    a=R.uniform(0,2*math.pi)
    y0,z0=r*math.cos(a),r*math.sin(a)
    nearw=(r/Rr)**6;amp=.02+.16*nearw;ph=R.uniform(0,100)
    xs=np.linspace(-Lp/2+.3,Lp/2-.3,140);P=[]
    for x in xs:
        dy=amp*N.noise(Vector((x*.9,ph,0)));dz=amp*N.noise(Vector((x*.9,ph,7)))
        yy,zz=y0+dy,z0+dz;rn=math.hypot(yy,zz)
        if rn>Rr*.99:yy*=Rr*.99/rn;zz*=Rr*.99/rn
        P.append((x,yy,zz+Rr+th))
    ends.append((P[-1],nearw));(hot if nearw>.75 and R.random()<.5 else lines).append(P)
for L,m_,w in((lines,st_m,.009),(hot,st_h,.011)):
    c=bpy.data.curves.new('s','CURVE');c.dimensions='3D';c.bevel_depth=w;c.bevel_resolution=1
    for P in L:
        sp_=c.splines.new('POLY');sp_.points.add(len(P)-1)
        for i,p in enumerate(P):sp_.points[i].co=(*p,1)
    o=bpy.data.objects.new('s',c);bpy.context.collection.objects.link(o);c.materials.append(m_)
bd=mat('bead','#cfe9ff',rough=.1,emit=.6,emitcol='#8fd0ff');B=sphere((0,0,-50),.035,bd,12)
for p_,w_ in ends:inst(B,p_)
area((-10,-10,14),(0,0,1),1500,3,'#fff0dc');area((10,12,9),(0,0,1),700,12,'#9fc0ff');area((6,6,3),(0,0,1.5),900,4,'#ffffff')
cam((Lp/2+8.5,-6.5,Rr+th+3.2),(Lp/2-1.2,0,Rr+th),42,5,(Lp/2,0,Rr+th))
render('turbulence-limit',exp=.4)
