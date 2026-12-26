# 最省材料的泡沫：左团是开尔文结构（BCC 点阵的 Voronoi 胞，全是十四面体），右团是韦尔–费伦结构（A15 点阵，两种泡：十二面体偏暖、十四面体偏冷）
# 膜面取平面（Voronoi），没有做真实的微弯曲；面数已逐胞核对
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);import _h
from scene import *
from scipy.spatial import Voronoi
reset('#2a3038',.9)
st=noise(mat('slate','#2c3037',rough=.45),2.2,'#1f2227','#3a3f47',bump=.2,bscale=34);box((0,0,-.3),(200,200,.6),st)
def film(name,tint):
    return mat(name,tint,rough=.03,alpha=.22,film=520,filmior=1.33,ior=1.33,coat=.6)
edge=mat('border','#e8f0ff',rough=.08,trans=.85,ior=1.33)
def lattice(basis,n=3):
    P=[];T=[]
    for i in range(-n,n+1):
        for j in range(-n,n+1):
            for k in range(-n,n+1):
                for b,t in basis:P.append((i+b[0],j+b[1],k+b[2]));T.append(t)
    return np.array(P,float),T
def cluster(basis,R0,offset,scale,mats,check):
    P,T=lattice(basis);V=Voronoi(P);c=P.mean(0)*0
    pick={i for i,p in enumerate(P) if np.linalg.norm(p-np.array(R0))<check}
    faces={};E=set()
    cnt={}
    for (a,b),rv in zip(V.ridge_points,V.ridge_vertices):
        if -1 in rv:continue
        for x in (a,b):
            if x in pick:cnt[x]=cnt.get(x,0)+1
        if a in pick or b in pick:
            key=tuple(sorted((a,b)));faces[key]=rv
    for x,nf in sorted(cnt.items()):print('cell',T[x],'faces',nf)
    for key,rv in faces.items():
        pts=[(V.vertices[v]-np.array(R0))*scale+np.array(offset) for v in rv]
        ty=T[key[0]] if key[0] in pick else T[key[1]]
        mesh(pts,[list(range(len(pts)))],mats[ty])
        for i in range(len(pts)):
            a,b=tuple(np.round(pts[i],4)),tuple(np.round(pts[(i+1)%len(pts)],4));E.add(tuple(sorted((a,b))))
    rods(list(E),.035*scale/1.6,edge,3)
bcc=[((0,0,0),'K'),((.5,.5,.5),'K')]
a15=[((0,0,0),'D'),((.5,.5,.5),'D'),((.25,0,.5),'T'),((.75,0,.5),'T'),((.5,.25,0),'T'),((.5,.75,0),'T'),((0,.5,.25),'T'),((0,.5,.75),'T')]
M={'K':film('fk','#cfe6ff'),'D':mat('fd','#ffb866',rough=.03,alpha=.45,film=520,filmior=1.33,coat=.6),'T':film('ft','#bfe3ff')}
cluster(bcc,(0,0,0),(-4.4,0,2.6),1.9,M,.9)
cluster(a15,(.25,.25,.25),(4.4,0,2.6),3.0,M,.6)
area((-12,-10,14),(0,0,2.5),2400,4,'#fff3e4');area((12,9,10),(0,0,2.5),1600,12,'#cfe0ff');area((0,14,5),(0,0,2.5),1400,14,'#ffffff');area((0,-14,2),(0,0,2.5),500,10,'#ffffff')
cam((0,-17,11),(0,0,2.2),40,8,(0,-1,2.6))
for o in bpy.data.objects:
    if o.type=="LIGHT":
        o.visible_camera=False
        if o.location.y>10:o.visible_glossy=False
render('kelvin-foam',exp=.4)
