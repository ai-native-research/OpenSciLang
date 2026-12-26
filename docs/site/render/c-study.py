# 多人独立研究再对照：五块各自的小木托盘排成一行，每盘上一摞同样的玻璃筹码（各自算出的结果）；并排后四摞一样高、一摞少一枚
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);import _h
from scene import *
R=random.Random(3)
reset('#1f2022',.3)
ln=noise(mat('linen','#232a33',rough=.9,sheen=.4),60,'#1b2028','#2c3440',bump=.15,bscale=400);box((0,0,-.2),(60,40,.4),ln)
oak=noise(mat('oak','#8a5a32',rough=.4,coat=.3),2.4,'#5e3a1e','#a06d3f',bump=.1,detail=9,stretch=(.25,6,1),dist=.7)
jade=mat('jade','#7fb79a',trans=.6,rough=.12,ior=1.5,sss=.2,coat=.3)
N=5;counts=[6,6,6,5,6];xs=[(i-(N-1)/2)*3.0 for i in range(N)];t=.3;rc=.66
for i,(x,n) in enumerate(zip(xs,counts)):
    box((x,0,.1),(2.3,2.3,.2),oak,.05).rotation_euler=(0,0,math.radians(R.uniform(-4,4)))
    for k in range(n):
        o=cyl((x+R.uniform(-.02,.02),R.uniform(-.02,.02),.2+t/2+k*(t+.002)),rc,t,jade,v=64)
        b=o.modifiers.new('b','BEVEL');b.width=.05;b.segments=3
top=.2+6*(t+.002)+.02
br=mat('brass','#c99a4e',metal=1,rough=.25);th=mat('thread','#d8241b',rough=.5,sheen=.6)
for s in(-1,1):cyl((s*8.0,0,top/2),.06,top+.15,br,v=24)
curve([(-8.0,0,top),(8.0,0,top)],.018,th)
spot((-6,-8,12),(xs[3],0,1.6),1500,8,.4,'#ffe6c0',.1)
area((-12,-9,12),(0,0,1),800,4,'#fff0dc');area((10,10,8),(0,0,1),500,12,'#a9c0ff');area((0,12,5),(0,0,1),400,10,'#d8e4ff')
cam((-2.5,-19,7.0),(0,.2,1.1),40,6,(0,0,1.2))
render('c-study',exp=.5)
