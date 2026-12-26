# 从一个数开始复核：四只同样的玻璃罐按 Fig.9 的四个计数装珠（TP 147752 / FN 2475 / FP 463 / TN 149310，高度与粒数按比例），
# 四根细线从罐里引出，汇到前面一枚铜片上；铜片下压着另一枚略错开的铜片（论文写 0.97，重算 0.98）
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE);import _h
from scene import *
R=random.Random(7)
reset('#1f2124',.3)
st=noise(mat('slate','#2a2c30',rough=.55),2.4,'#1b1c20','#36383d',bump=.2,bscale=30);box((0,0,-.2),(60,40,.4),st)
glass=mat('glass','#f4f7fa',trans=1,rough=.03,ior=1.47)
def shadowless(m):   # 让阴影光线穿过玻璃，罐内珠子才有直射光
    t=m.node_tree;n=t.nodes;o=n['Material Output'];p=n['Principled BSDF'];lp=n.new('ShaderNodeLightPath');tr=n.new('ShaderNodeBsdfTransparent');mx=n.new('ShaderNodeMixShader')
    t.links.new(lp.outputs['Is Shadow Ray'],mx.inputs[0]);t.links.new(p.outputs[0],mx.inputs[1]);t.links.new(tr.outputs[0],mx.inputs[2]);t.links.new(mx.outputs[0],o.inputs['Surface'])
shadowless(glass)
C={'TP':147752,'FN':2475,'FP':463,'TN':149310}
order=['TP','FN','FP','TN'];xs=[-5.4,-1.8,1.8,5.4];Y=2.6
Rj,Hj,Hmax=1.15,5.0,4.3;rb=.06          # 罐内半径、罐高、最大装填高度、珠半径
ok=noise(mat('beadok','#e6d3a8',rough=.35,coat=.4),60,'#cdb07a','#f5ead0',bump=.3,bscale=90)
er=mat('beader','#a8321f',rough=.3,coat=.5)
bead=sphere((0,0,-50),rb,er,16)
mouths=[]
for k,x in zip(order,xs):
    # 玻璃罐：外壁、内壁合成厚壁，底座
    bpy.ops.mesh.primitive_cylinder_add(radius=Rj+.07,depth=Hj,vertices=96,location=(x,Y,Hj/2+.08),end_fill_type='NOTHING');t=bpy.context.object;t.data.materials.append(glass)
    so=t.modifiers.new('s','SOLIDIFY');so.thickness=.07;so.offset=-1
    cyl((x,Y,.04),Rj+.07,.08,glass,v=96)
    h=Hmax*C[k]/C['TN']
    if h>.4:
        cyl((x,Y,.08+h/2),Rj-.005,h,ok,v=96)
        top=.08+h
        for i in range(260):   # 表层珠子
            a=R.uniform(0,2*math.pi);r=math.sqrt(R.random())*(Rj-rb-.01)
            o=inst(bead,(x+r*math.cos(a),Y+r*math.sin(a),top+R.uniform(-.02,.03)));o.data=o.data.copy();o.data.materials[0]=ok
    else:
        # 少量珠子：FN 一层约 n 粒，FP 按 463/2475 比例
        n=int(round(120*C[k]/C['FN']))   # FN 120 粒，FP 按比例约 22 粒
        placed=[]
        while len(placed)<n:
            a=R.uniform(0,2*math.pi);r=math.sqrt(R.random())*(Rj-rb-.01);p=(x+r*math.cos(a),Y+r*math.sin(a))
            if all((p[0]-q[0])**2+(p[1]-q[1])**2>(2.02*rb)**2 for q in placed):placed.append(p)
        for p in placed:inst(bead,(p[0],p[1],.08+rb))
        top=.08+2*rb
    mouths.append((x,top))
# 前方的数：两枚铜片，下面一枚（论文值）与上面一枚（重算值）略错开
br=mat('brass','#c99a4e',metal=1,rough=.22);br2=mat('brass2','#a97c3a',metal=1,rough=.32)
CX,CY=0,-4.2
cyl((CX+.2,CY+.06,.06),.75,.11,br2,v=96);cyl((CX,CY,.18),.75,.11,br,v=96)
# 四根线：从珠堆里升出罐口，翻过罐沿落到桌面，再汇到铜片
th=mat('thread','#ece6da',rough=.6,sheen=.7)
for (x,top),k in zip(mouths,order):
    tx=CX+(x/5.4)*.42;ty=CY+.5
    P=[(x,Y-.2,top-.03),(x,Y-.5,top+.25),(x,Y-Rj*.75,Hj+.12),(x,Y-Rj-.02,Hj+.18),(x,Y-Rj-.12,Hj-.1),(x,Y-Rj-.14,Hj-.5)]
    # 沿外壁下落
    P+=[(x,Y-Rj-.12,z) for z in np.linspace(Hj-.8,.3,5)]
    P+=[(x,Y-Rj-.6,.03)]
    for t in np.linspace(0,1,9)[1:]:
        P.append((x+(tx-x)*t,(Y-Rj-.6)+(ty-(Y-Rj-.6))*t,.03+ .0*t))
    P+=[(tx*.5,CY+.25,.2),(CX,CY,.25)]
    curve(P,.022,th)
spot((-7,-9,13),(CX,CY,.2),3400,7,.4,'#ffe0b0',.1)
area((-14,-3,10),(0,1,2),1300,5,'#fff0dc');area((-2,-12,4),(0,2,2),350,8,'#fff4e6');area((11,10,7),(0,1,2),450,12,'#a9c0ff')
cam((-3,-18,7.6),(0,.2,2.0),40,6,(CX,CY+2,1))
render('m-transit',exp=.55)
