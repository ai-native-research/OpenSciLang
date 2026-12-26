# 冰：读取仓库 .xyz 真实坐标
# 坐标来自 OpenSciLang problems/ice/files/ice-baseline（tip4p-n90.xyz、tip4p-n293-ice.xyz），UknownPerson，CC BY 4.0
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);import _h
from scene import *
import json
D=json.load(open(os.path.join(HERE,'ice.json')));reset('#07101f',.5)
fr=mat('fr','#dfe8f0',rough=.38,trans=.6,ior=1.35);cl=mat('cl','#7cc4ff',rough=.04,trans=.75,ior=1.33,emit=.12,emitcol='#2b8cff');rd=mat('rd','#c9d6e2',rough=.35,trans=.4,ior=1.3,alpha=.55);rc=mat('rc','#8fd0ff',rough=.05,trans=.6,ior=1.33,emit=.22,emitcol='#2b8cff')
import numpy as np
from mathutils import Matrix
S=sphere((0,0,-99),.42,fr,24);C=sphere((0,0,-99),.66,cl,32)
for n,cx,cz in(('90',-14,-3.5),('293',7.5,0)):
    d=D[n];P=np.array(d['o']);P-=P.mean(0);core=set(d['core'])
    if core:
        # 沿六边形通道方向看：在球面上找核心投影最集中的方向
        K=P[list(core)];best=None
        for v in np.random.default_rng(1).normal(size=(6000,3)):
            v/=np.linalg.norm(v);u=np.cross(v,[.3,.5,.81]);u/=np.linalg.norm(u);w=np.cross(v,u);p=K@np.c_[u,w];dd=np.linalg.norm(p[:,None]-p[None],axis=-1);s=np.exp(-(dd/.5)**2).sum()
            if best is None or s>best[0]:best=(s,u,w,v)
        _,u,w,v=best;P=np.c_[P@u,-(P@v),P@w];t=.13;P=P@np.array([[np.cos(t),np.sin(t),0],[-np.sin(t),np.cos(t),0],[0,0,1]]);print('score',best[0])
    P+=[cx,0,cz]
    for i,p in enumerate(P):inst(C if i in core else S,p.tolist())
    rods([(P[a],P[b]) for a,b in d['b'] if a in core and b in core],.17,rc,3);rods([(P[a],P[b]) for a,b in d['b'] if not(a in core and b in core)],.085,rd)
area((-22,-22,28),(0,0,0),34000,10,'#eef5ff');area((20,25,10),(5,0,0),26000,14,'#6fa8ff');area((25,-20,-15),(5,0,0),2500,12,'#6f8fff')
cam((-1,-84,5),(-1,0,0),66,1.6,(7,-3,0))
render('ice')
