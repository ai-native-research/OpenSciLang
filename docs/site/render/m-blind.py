# 先独立读，再看答案：一排五个隔开的木格，每格一张折好、封了蜡的答卷和一支铅笔；隔板之外，最后面一张反扣着的答案卡被单独照亮
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);import _h
from scene import *
R=random.Random(11)
reset('#211f1d',.3)
wd=noise(mat('walnut','#4a2f1e',rough=.7),2.0,'#2a180d','#5e3c24',bump=.12,detail=9,stretch=(.3,5,1),dist=.8);box((0,0,-.2),(60,40,.4),wd)
pan=noise(mat('panel','#3b3e44',rough=.7),20,'#30333a','#464a52',bump=.05,bscale=200)
pm=noise(mat('paper','#f1ece1',rough=.85,sss=.05),80,'#e8e2d4','#f8f5ee',bump=.04,bscale=300)
wax=noise(mat('wax','#9c1c16',rough=.3,coat=.6),30,'#7a120e','#b52a20',bump=.4,bscale=60)
pw=mat('pencilwood','#c9a46a',rough=.5);pp=mat('pencilpaint','#c8a23a',rough=.4,coat=.3);gr=mat('graphite','#222',rough=.3,metal=.5)
N=5;Wc=2.5;D=4.2;Hd=2.2
xs=[(i-(N-1)/2)*Wc for i in range(N)]
box((0,0,.05),(N*Wc+.3,D,.1),pan,.03)   # 底板把隔板连成一体
for i in range(N+1):
    x=(i-N/2)*Wc;box((x,0,Hd/2),(.1,D,Hd),pan,.02)
for i,x in enumerate(xs):
    a=math.radians(R.uniform(-14,14));cx,cy=x+R.uniform(-.25,.25),R.uniform(-.9,-.3)
    # 折成两半的纸：两片略张开的薄板
    for s in(-1,1):
        o=box((0,s*.33,.0),(1.3,.66,.012),pm);o.location=(cx,cy,.03+ (.04 if s>0 else 0))
        o.rotation_euler=(math.radians(s*5),0,a)
        o.location=(cx-s*.33*math.sin(a)*0,cy,.135+(.05 if s>0 else .0))
    seal=cyl((cx,cy,.21),.16,.05,wax,v=48);seal.rotation_euler=(0,0,R.uniform(0,6))
    # 铅笔
    pa=math.radians(R.uniform(20,160));px,py=x+R.uniform(-.2,.2),R.uniform(.6,1.2);L=1.5
    p=cyl((px,py,.17),.07,L,pp,(math.pi/2,0,pa),6);
    d=(math.cos(pa+math.pi/2),math.sin(pa+math.pi/2))
    tip=(px+d[0]*(L/2+.12),py+d[1]*(L/2+.12),.17);cyl(tip,.07,.24,pw,(math.pi/2,0,pa+math.pi),6,r2=.012)
# 隔板后面：一张反扣的答案卡，放在矮台上
CY=D/2+2.6
box((0,CY,.8),(3.0,1.9,1.6),noise(mat('oak','#8a5a32',rough=.4,coat=.3),2.4,'#5e3a1e','#a06d3f',bump=.1,detail=9,stretch=(.25,6,1),dist=.7),.04)
box((0,CY,1.615),(2.0,1.3,.03),noise(mat('cardback','#7a2a22',rough=.6),25,'#6a221c','#8a3329',bump=.03,bscale=200),.01)
spot((-4,CY-3,9),(0,CY,1.6),3000,14,.6,'#ffe6c0',.08)
area((-12,-10,12),(0,0,1),1000,4,'#fff0dc');area((10,10,8),(0,0,1),300,12,'#a9c0ff');area((2,-14,5),(0,0,1),250,10)
cam((-2.5,-15.5,9.2),(0,1.0,.6),40,6,(0,-.5,.2))
render('m-blind',exp=.7)
