# 量子自旋液体：石板上三块 6×6 方格的铜磁针。左：Néel 交错（上下相间）；右：价键固体（相邻两针成对、按列排）；中间：方向不定，罩在雾里
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);import _h
from scene import *
R=random.Random(7)
reset('#1d2126',.4)
st=noise(mat('slate','#2b2e33',rough=.5),2.2,'#1b1d21','#383c42',bump=.25,bscale=34);box((0,0,-.3),(60,40,.6),st)
cu=noise(mat('copper','#c7744a',metal=1,rough=.28),6,'#a85a34','#d98a5e',bump=.05)
dk=mat('dark','#3b4652',metal=1,rough=.35);pin=mat('pin','#d9d4c8',metal=1,rough=.2)
def needle(p,th,ph):  # th 与竖直的夹角，ph 方位角；北极铜色，南极深色
    d=Vector((math.sin(th)*math.cos(ph),math.sin(th)*math.sin(ph),math.cos(th)));c=Vector(p)
    a=cyl(c+d*.36,.15,.72,cu,v=24,r2=.02);a.rotation_mode='QUATERNION';a.rotation_quaternion=d.to_track_quat('Z','Y')
    b=cyl(c-d*.36,.15,.72,dk,v=24,r2=.02);b.rotation_mode='QUATERNION';b.rotation_quaternion=(-d).to_track_quat('Z','Y')
    sphere(c,.11,pin,16)
N=4;sp=1.75;H=.9
for cx,kind in((-8.2,'neel'),(0,'liq'),(8.2,'vbs')):
    for i in range(N):
        for j in range(N):
            x=cx+(i-(N-1)/2)*sp;y=(j-(N-1)/2)*sp
            cyl((x,y,H/2),.02,H,pin,v=8);sphere((x,y,.03),.06,pin,12)
            if kind=='neel':needle((x,y,H+.08),math.pi/2,0 if (i+j)%2==0 else math.pi)
            elif kind=='vbs':  # 成对：(0,1),(2,3),(4,5) 列内两针反向，像单态
                needle((x,y,H+.08),math.pi/2,(math.pi/2 if i%2==0 else -math.pi/2) if i<N-1 else math.pi/2+math.pi*(j%2))
            else:needle((x,y,H+.08),math.acos(R.uniform(-1,1)),R.uniform(0,2*math.pi))
    if kind=='vbs':
        for i in range(0,N-1,2):
            for j in range(N):
                x=cx+(i-(N-1)/2)*sp;y=(j-(N-1)/2)*sp;rod((x,y,.08),(x+sp,y,.08),.05,cu)
# 中间的雾
fog=bpy.data.materials.new('fog');fog.use_nodes=True;nt=fog.node_tree;nt.nodes.remove(nt.nodes['Principled BSDF'])
v=nt.nodes.new('ShaderNodeVolumePrincipled');v.inputs['Color'].default_value=srgb('#d4dce8')
tc=nt.nodes.new('ShaderNodeTexCoord');g=nt.nodes.new('ShaderNodeTexGradient');g.gradient_type='SPHERICAL';nt.links.new(tc.outputs['Object'],g.inputs[0])
nz=nt.nodes.new('ShaderNodeTexNoise');nz.inputs['Scale'].default_value=2.5;nt.links.new(tc.outputs['Object'],nz.inputs[0])
m1=nt.nodes.new('ShaderNodeMath');m1.operation='MULTIPLY';nt.links.new(g.outputs[1],m1.inputs[0]);nt.links.new(nz.outputs[0],m1.inputs[1])
m2=nt.nodes.new('ShaderNodeMath');m2.operation='MULTIPLY';m2.inputs[1].default_value=.9;nt.links.new(m1.outputs[0],m2.inputs[0]);nt.links.new(m2.outputs[0],v.inputs['Density'])
nt.links.new(v.outputs[0],nt.nodes['Material Output'].inputs['Volume'])
f=sphere((0,0,1.0),1,fog,32);f.scale=(4.2,4.2,2.2)
area((-12,-9,14),(0,0,1),3800,4,'#fff0dc');area((12,10,8),(0,0,1),700,10,'#9fc0ff');area((0,-14,4),(0,0,1),250,8)
cam((0,-19,17),(0,.3,.6),46,9,(0,-1,1))
render('quantum-spin-liquid',exp=.5)
