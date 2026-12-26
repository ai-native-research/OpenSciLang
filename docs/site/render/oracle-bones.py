# 未释读的甲骨文字：九块骨片摆在深色布上。外形和刻痕都取自同一个未释读字（编号 7b9lf）在九片甲骨上的拓片
# 拓片来源：OBIMD（Li、Luo、Liang 等，CC BY 4.0），经 OpenSciLang problems/oracle-bones/sightings/7b9lf.jpg
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);import _h
from scene import *
from PIL import Image
R=random.Random(9)
reset('#1a1714',.3)
cl=noise(mat('cloth','#2b2622',rough=.95,sheen=.6),40,'#201c19','#37302a',bump=.25,bscale=160);box((0,0,-.2),(60,40,.4),cl)
TX=os.path.join(HERE,'tex','oracle')
def bone(k,cx,cy,rot,size=3.2):
    M=np.asarray(Image.open(f'{TX}/m{k}.png').resize((90,90)))>128
    n=90;V=[];F=[];U=[];idx={}
    for j in range(n):
        for i in range(n):
            if M[n-1-j,i]:
                u,v=i/(n-1),j/(n-1);x=(u-.5)*size;y=(v-.5)*size;z=.18+.25*(1-((u-.5)**2+(v-.5)**2)*2.2)
                idx[(i,j)]=len(V);V.append((x,y,z));U.append((u,v))
    for j in range(n-1):
        for i in range(n-1):
            q=[(i,j),(i+1,j),(i+1,j+1),(i,j+1)]
            if all(p in idx for p in q):F.append(tuple(idx[p] for p in q))
    m=bpy.data.materials.new(f'bone{k}');m.use_nodes=True;nt=m.node_tree;N_=nt.nodes;L=nt.links;p=N_['Principled BSDF']
    p.inputs['Roughness'].default_value=.62;p.inputs['Subsurface Weight'].default_value=.08
    t=N_.new('ShaderNodeTexImage');t.image=bpy.data.images.load(f'{TX}/g{k}.png');t.image.colorspace_settings.name='Non-Color';t.extension='CLIP'
    nz=N_.new('ShaderNodeTexNoise');nz.inputs['Scale'].default_value=7;nz.inputs['Detail'].default_value=10
    cr=N_.new('ShaderNodeValToRGB');cr.color_ramp.elements[0].color=srgb('#a88f6c');cr.color_ramp.elements[1].color=srgb('#e3d2b2');L.new(nz.outputs[0],cr.inputs[0])
    mx=N_.new('ShaderNodeMix');mx.data_type='RGBA';L.new(t.outputs[0],mx.inputs[0]);L.new(cr.outputs[0],mx.inputs[6]);mx.inputs[7].default_value=srgb('#4a3826');L.new(mx.outputs[2],p.inputs['Base Color'])
    b=N_.new('ShaderNodeBump');b.inputs['Strength'].default_value=.9;b.inputs['Distance'].default_value=.04;b.invert=True
    ad=N_.new('ShaderNodeMath');ad.operation='ADD';L.new(t.outputs[0],ad.inputs[0]);nm=N_.new('ShaderNodeMath');nm.operation='MULTIPLY';nm.inputs[1].default_value=.15;L.new(nz.outputs[0],nm.inputs[0]);L.new(nm.outputs[0],ad.inputs[1])
    L.new(ad.outputs[0],b.inputs['Height']);L.new(b.outputs[0],p.inputs['Normal'])
    o=mesh(V,F,m,f'b{k}');uv=o.data.uv_layers.new()
    for l in o.data.loops:uv.data[l.index].uv=U[l.vertex_index]
    s=o.modifiers.new('s','SOLIDIFY');s.thickness=.22;s.offset=-1
    smooth(o);o.location=(cx,cy,0);o.rotation_euler=(0,0,math.radians(rot));return o
pos=[(-7.2,2.6),(-3.6,3.0),(0,2.7),(3.6,3.1),(7.2,2.6),(-7.4,-1.0),(-3.7,-.8),(0,-1.1),(3.7,-.7)]
pos=[(-3.9+3.9*(k%3)+R.uniform(-.25,.25),3.6-3.6*(k//3)+R.uniform(-.2,.2)) for k in range(9)]
for k,(x,y) in enumerate(pos):bone(k,x,y,R.uniform(-8,8))
area((-16,-4,6),(0,0,0),1800,3,'#ffe9cc')  # 低角度侧光，显出刻痕
area((8,-10,14),(0,0,0),700,10,'#ffffff');area((10,12,8),(0,0,0),250,12,'#9fb6ff')
cam((0,-12.5,15),(0,-.3,0),40,6,(0,-.3,0))
render('oracle-bones',exp=.6)
