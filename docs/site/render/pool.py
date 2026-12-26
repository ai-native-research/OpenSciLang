# 待验证题库：一只卡片目录抽屉，几十张同样的索引卡按文献分组排着，只有一张被抽起、被灯照亮
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);import _h
from scene import *
R=random.Random(4)
reset('#24211e',.35)
st=noise(mat('slate','#2a2b2e',rough=.55),2.4,'#1c1d20','#36373b',bump=.2,bscale=30);box((0,0,-.2),(60,40,.4),st)
oak=noise(mat('oak','#8a5a32',rough=.4,coat=.3),2.4,'#5e3a1e','#a06d3f',bump=.1,detail=9,stretch=(.25,6,1),dist=.7)
# 抽屉：长 14（y 方向），宽 5，高 3
W,Lg,H=5.2,14,2.6
box((0,0,.15),(W,Lg,.3),oak,.03);box((-W/2+.12,0,H/2),(.24,Lg,H),oak,.03);box((W/2-.12,0,H/2),(.24,Lg,H),oak,.03)
box((0,-Lg/2+.12,H/2+.2),(W,.24,H+.4),oak,.04);box((0,Lg/2-.12,H/2),(W,.24,H),oak,.03)
br=mat('brass','#c8964a',metal=1,rough=.25);cyl((0,-Lg/2-.15,H*.62),.12,.6,br,(math.pi/2,0,0),24);box((0,-Lg/2-.02,H*.95),(1.3,.04,.55),br,.02)
card=noise(mat('card','#efe6d2',rough=.85,sss=.05),40,'#e6dcc6','#f6efdf',bump=.03,bscale=200)
tab=mat('tab','#c9b48c',rough=.8)
ys=np.arange(-Lg/2+.8,Lg/2-.5,.19);pick=len(ys)//2+3
for i,y in enumerate(ys):
    if i%14==0:  # 分组隔卡（略高、带凸舌）
        box((0,y,1.62+.25),(W-.55,.035,3.0),tab,.0);continue
    lift=2.6 if i==pick else 0
    o=box((0,y,1.55+lift),(W-.6,.03,2.8),card,.0);o.rotation_euler=(math.radians(R.uniform(-3,3)+ (8 if i==pick else 0)),0,math.radians(R.uniform(-.6,.6)))
    if i==pick:PK=(0,y,1.55+lift)
spot((-6,PK[1]-6,13),(0,PK[1],PK[2]+.4),3200,16,.45,'#ffe2b8',.15)
area((-12,-12,12),(0,0,1),1100,8,'#ffe9d0');area((10,10,8),(0,0,1),420,10,'#a9c0ff')
cam((-13,-15,10.5),(0,.4,2.0),44,5,PK)
render('pool',exp=.7)
