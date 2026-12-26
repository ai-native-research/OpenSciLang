# 多个 AI 同错：把抽象概念变成光照关系
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);import _h
from scene import *
reset('#2a2420',.35)
wd=noise(mat('wood','#4a2c1a',rough=.42,coat=.25),2.2,'#23130a','#5e3a21',bump=.18,detail=9,stretch=(.35,5,1),dist=.8);box((0,0,-.2),(44,34,.4),wd)
pm=mat('paper','#fff',rough=.85);n=pm.node_tree.nodes;t=n.new('ShaderNodeTexImage');t.image=bpy.data.images.load(os.path.join(HERE,'draft.jpg'));pm.node_tree.links.new(t.outputs[0],n['Principled BSDF'].inputs['Base Color'])
import numpy as np
from mathutils import noise as N
V=[];F=[];U=[];k=80;pw,ph=15,10.5
for j in range(k+1):
    for i in range(k+1):
        u,v=i/k,j/k;x=(u-.5)*pw;y=(v-.5)*ph;c=max(abs(u-.5),abs(v-.5))*2;V.append((x,y,.09+.06*N.noise(Vector((x*.5,y*.5,1)))+.35*max(0,(u-.86)/.14)**2*max(0,(.3-v)/.3)));U.append((u,v))
for j in range(k):
    for i in range(k):q=j*(k+1)+i;F.append((q,q+1,q+k+2,q+k+1))
o=mesh(V,F,pm);uv=o.data.uv_layers.new()
for l in o.data.loops:uv.data[l.index].uv=U[l.vertex_index]
smooth(o)
BL=Vector(((1960/3000-.5)*pw,(.5-1150/2100)*ph,0));T=Vector((-2.9,.5,0))
br=noise(mat('br','#b98a3c',metal=1,rough=.28),3,'#8c6426','#d3a650',bump=.05);inn=mat('in','#f4e6c8',rough=.5,emit=.35,emitcol='#ffd9a0');bu=mat('bulb','#fff',emit=7,emitcol='#ffcf8a')
def lamp(bx,by,tgt,e,ang,hh=5.0,reach=.42,col='#ffdcaa'):
    b=Vector((bx,by,0));cyl(b+Vector((0,0,.12)),.85,.24,br);d=(tgt-b);d.z=0;dn=d.normalized()
    el=b-dn*.9+Vector((0,0,hh*.62));hd=b+dn*min(d.length*reach,2.6)+Vector((0,0,hh))
    rod(b+Vector((0,0,.2)),el,.07,br,20);rod(el,hd,.07,br,20);sphere(el,.16,br,24)
    ax=(tgt-hd).normalized();q=ax.to_track_quat('Z','Y')
    prof=[(.0,-.55),(.16,-.55),(.2,-.38),(.34,-.3),(.62,.0),(.8,.42),(.84,.55)];seg=64
    for mm,sc in((br,1),(inn,.95)):
        V=[];F=[]
        for r,z in prof:
            for i in range(seg):a=2*math.pi*i/seg;V.append(hd+q@Vector((r*sc*math.cos(a),r*sc*math.sin(a),z+(0 if sc==1 else .015))))
        for a in range(len(prof)-1):
            for i in range(seg):F.append((a*seg+i,a*seg+(i+1)%seg,(a+1)*seg+(i+1)%seg,(a+1)*seg+i))
        smooth(mesh(V,F,mm))
    sphere(hd+ax*.12,.2,bu,24);spot(hd+ax*.6,tgt,e,ang,.16,col,.05)
R_=random.Random(2)
for x,y,h in((-10.2,-1.8,4.9),(-10.4,1.6,5.4),(-9.4,4.9,5.0),(-6.6,6.9,5.5),(-3.4,7.3,5.0),(-.2,7.4,5.5),(3.0,7.1,5.0),(-9.2,-5.0,4.6)):
    hp=Vector((x,y,0));dist=((T-hp).length*.6**0);lamp(x,y,T,190,math.degrees(2*math.atan(1.62/max(4,((T-hp).length-2.6)**2+h*h)**.5)),h)
lamp(9.7,1.6,BL+Vector((.42,.05,0)),190,9.5,4.8,col='#ffe6c4')
area((9,-9,15),(-3,2,2),620,10,'#8fa8d8')
cam((3.0,-17.6,14.6),(-.7,1.5,1.0),30)
render('ai-collaboration',exp=.85)
