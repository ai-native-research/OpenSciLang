# 地幔深处：剖开四分之一的石质地球。核半径 3480/6371，黄铜地核；核幔边界上两侧各隆起一片低速区（形状示意），用颜色更深的石材
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);import _h
from scene import *
reset('#1c1a18',.35)
wd=noise(mat('stand','#2a2622',rough=.6),2.2,'#1a1715','#36312c',bump=.2,bscale=30);box((0,0,-.3),(60,40,.6),wd)
Re=4.0;Rc=Re*3480/6371;C=Vector((0,0,Re+.9))
mant=noise(mat('mantle','#b8a48a',rough=.6),3.5,'#8f7a62','#cdb89c',bump=.3,bscale=26)
crust=noise(mat('crust','#55606a',rough=.55),2.5,'#3c4650','#6c7884',bump=.35,bscale=18)
llsvp=noise(mat('llsvp','#7a3b26',rough=.55),5,'#5e2a1a','#9a4c32',bump=.3,bscale=30)
core=noise(mat('core','#c8964a',metal=1,rough=.3),4,'#a7782f','#dcae63',bump=.08)
br=mat('brass','#b8893f',metal=1,rough=.25)
def carve(o,eps=0):  # 切掉 x>0,y<0 的四分之一（朝向镜头的楔形）
    b=bpy.data.objects.new('cut',None)
    bpy.ops.mesh.primitive_cube_add(size=1,location=(C.x+Re*1.2/2+eps,C.y-Re*1.2/2-eps,C.z));k=bpy.context.object;k.scale=(Re*1.2,Re*1.2,Re*2.6)
    m=o.modifiers.new('b','BOOLEAN');m.operation='DIFFERENCE';m.object=k;m.solver='EXACT'
    bpy.context.view_layer.objects.active=o;bpy.ops.object.modifier_apply(modifier='b');bpy.data.objects.remove(k)
    return o
o=sphere(C,Re,crust,128);sm=o.modifiers.new('s','SOLIDIFY');sm.thickness=.06;sm.offset=-1;bpy.context.view_layer.objects.active=o;bpy.ops.object.modifier_apply(modifier='s');carve(o)
o=sphere(C,Re-.055,mant,128);carve(o)
# 低速区：两个扁平穹顶贴在核幔边界上，分别位于剖面两侧（+x 半面 与 -y 半面）
def dome(dirv):
    d=Vector(dirv).normalized();o=sphere(C+d*Rc,1,llsvp,64);o.scale=(1.35,1.35,.55)
    o.rotation_mode='QUATERNION';o.rotation_quaternion=d.to_track_quat('Z','Y');bpy.context.view_layer.update();carve(o,.012)
dome((0,-1,.18));dome((1,0,-.1))
o=sphere(C,Rc,core,96);carve(o,.02)
cyl((0,0,.25),1.6,.5,br,v=96);cyl((0,0,.7),.25,.9,br,v=32)
area((14,-12,14),C,2600,3,'#fff0dc');area((-12,-10,10),C,500,8,'#ffe6cc');area((12,10,8),C,700,10,'#a9c4ff');area((8,-12,4),C,300,8)
cam((9.5,-15.5,9.8),C+Vector((0,0,-.2)),48,6,C)
render('deep-mantle',exp=.4)
