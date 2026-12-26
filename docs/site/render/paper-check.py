# 论文复核：五张纸侧立拉开间距，一根红线依次穿过；只有第三张纸上穿孔偏移，线在那里折弯
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);import _h
from scene import *
reset('#2a2724',.35)
wd=noise(mat('wood','#5a3a24',rough=.45,coat=.2),2.0,'#2e1b0f','#6b4529',bump=.15,detail=9,stretch=(.3,5,1),dist=.8);box((0,0,-.2),(60,40,.4),wd)
pm=noise(mat('paper','#f4f1ea',rough=.8,sss=.06),80,'#ebe6dc','#faf8f3',bump=.04,bscale=300)
red=mat('thread','#d8241b',rough=.5,sheen=.6,emit=.15,emitcol='#ff2a1a')
xs=[-8,-4,0,4,8];hole=[(3.6,0)]*5;hole[2]=(3.2+1.25,0)   # 第三张孔位上移 0.9
pts=[]
for i,x in enumerate(xs):
    o=box((x,0,3.46),(.04,4.6,6.2),pm,.0);o.rotation_euler=(0,0,math.radians(3*(i-2)*.4))
    box((x,0,.18),(.7,5.2,.36),mat('blk%d'%i,'#8a6a4a',rough=.5),.05)
    # 纸上的打孔（深色小圆）
    h=cyl((x-.03,hole[i][1],hole[i][0]),.07,.1,mat('hole%d'%i,'#3a2a20',rough=.9),(0,math.pi/2,0),24)
    pts.append((x,hole[i][1],hole[i][0]))
P=[(-14,0,3.6)]+pts+[(14,0,3.6)]
# 细分成平滑但在第三张处折角的线
L=[]
for a,b in zip(P[:-1],P[1:]):
    for t in np.linspace(0,1,12,endpoint=False):L.append(tuple(np.array(a)*(1-t)+np.array(b)*t))
L.append(P[-1]);curve(L,.045,red)
area((-12,-10,14),(0,0,3),2600,3,'#fff1de');area((10,12,9),(0,0,3),500,10,'#b9ccff');area((2,-14,4),(0,0,3),300,8)
cam((-5,-25,7.8),(.3,0,3.2),40,8,(0,0,3.6))
render('paper-check',exp=.4)
