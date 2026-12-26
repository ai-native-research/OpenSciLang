# 草稿纸式公式图：按计算工具的步骤分栏推演，手写字体，行和栏都有倾斜、大小不一；红笔打勾打叉、框出结论、划掉重写
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt,io,os,math,random
from PIL import Image,ImageDraw
plt.rcParams.update({'mathtext.fontset':'custom','mathtext.rm':'Ink Free','mathtext.it':'Ink Free','mathtext.bf':'Ink Free','mathtext.fallback':'cm','font.family':'Ink Free'})
W,H=1536,960;INK='#1f2a44';PEN='#c2412d';GREY='#6a7184'
def render(s,size,col):
    f=plt.figure(figsize=(.1,.1),dpi=100);f.text(0,0,s,fontsize=size,color=col);b=io.BytesIO()
    f.savefig(b,format='png',dpi=150,transparent=True,bbox_inches='tight',pad_inches=.05);plt.close(f);b.seek(0);return Image.open(b).convert('RGBA')
def wob(R,pts,amp=2.2):return [(x+R.uniform(-amp,amp),y+R.uniform(-amp,amp)) for x,y in pts]
def deco(R,im,op):
    pad=34 if ('C' in op or 'B' in op) else 10;ext=70 if any(c in op for c in 'kx?') else 0
    w,h=im.size;c=Image.new('RGBA',(w+2*pad+ext,h+2*pad),(0,0,0,0));c.alpha_composite(im,(pad,pad));d=ImageDraw.Draw(c)
    if 'B' in op:
        P=[(pad-14,pad-10),(pad+w+14,pad-12),(pad+w+12,pad+h+10),(pad-12,pad+h+12),(pad-15,pad-6)]
        for i in range(len(P)-1):d.line(wob(R,[P[i],P[i+1]],2),fill=INK,width=3)
    if 'C' in op:
        cx,cy=pad+w/2,pad+h/2;rx,ry=w/2+22,h/2+16;a0=R.uniform(0,6.28)
        d.line([(cx+rx*math.cos(a0+t/40*6.6)+R.uniform(-1.5,1.5),cy+ry*math.sin(a0+t/40*6.6)+R.uniform(-1.5,1.5)) for t in range(41)],fill=PEN,width=3)
    if 'S' in op:
        y=pad+h*.5;d.line(wob(R,[(pad-6,y+4),(pad+w+6,y-5)],1.5),fill=PEN,width=3)
    x0=pad+w+18;ym=pad+h/2
    if 'k' in op:d.line([(x0,ym),(x0+12,ym+14),(x0+38,ym-20)],fill=PEN,width=4,joint='curve')
    if 'x' in op:d.line([(x0,ym-14),(x0+28,ym+14)],fill=PEN,width=4);d.line([(x0+28,ym-14),(x0,ym+14)],fill=PEN,width=4)
    if '?' in op:d.text((x0,ym-24),'?',fill=PEN,font_size=44)
    if 'U' in op:d.line(wob(R,[(pad,pad+h+6),(pad+w,pad+h+3)],1.5),fill=PEN,width=3)
    return c
def column(R,lines):
    ims=[]
    for t,op in lines:
        size={'L':48,'n':22,'s':27}.get(next((c for c in op if c in 'Lns'),''),34)
        col=PEN if 'r' in op else GREY if 'n' in op else INK
        ims.append(deco(R,render(t,size*R.uniform(.78,1.25),col),op).rotate(R.uniform(-4,4),expand=True,resample=Image.BICUBIC))
    w=max(i.width for i in ims)+50;h=sum(i.height for i in ims)+10*len(ims)
    c=Image.new('RGBA',(w,h),(0,0,0,0));y=0
    for im in ims:c.alpha_composite(im,(int(R.uniform(0,46)),y));y+=im.height+int(R.uniform(-4,12))
    return c.crop(c.getbbox())
import numpy as np
def sheet(k,cols,seed=1,extra=()):
    R=random.Random(seed);canvas=Image.new('RGBA',(W,H),(255,255,255,255));x=24;occ=np.zeros((H,W),bool)
    for c in cols:
        fw=c.get('w',1/len(cols))
        im=column(R,c['lines']).rotate(c.get('tilt',R.uniform(-6,6)),expand=True,resample=Image.BICUBIC)
        rw,rh=(W-48)*fw,H-40;sc=min(rw/im.width,rh/im.height,1.8);im=im.resize((int(im.width*sc),int(im.height*sc)),Image.LANCZOS)
        px,py=int(x+(rw-im.width)/2),int(20+(rh-im.height)*R.uniform(.15,.85));canvas.alpha_composite(im,(px,py));x+=rw
        a=np.array(im)[...,3]>10;occ[py:py+a.shape[0],px:px+a.shape[1]]|=a[:H-py,:W-px]
    from scipy.ndimage import binary_dilation
    occ=binary_dilation(occ,iterations=14)
    for t,op in list(extra):
        size=R.uniform(20,34);col=PEN if 'r' in op else R.choice([GREY,GREY,INK])
        g=deco(R,render(t,size,col),op).rotate(R.uniform(-11,11),expand=True,resample=Image.BICUBIC);a=np.array(g)[...,3]>10
        for _ in range(250):
            px,py=int(R.uniform(4,W-g.width-4)),int(R.uniform(4,H-g.height-4))
            if px<0 or py<0:break
            if not (occ[py:py+a.shape[0],px:px+a.shape[1]]&a).any():
                canvas.alpha_composite(g,(px,py));occ[py:py+a.shape[0],px:px+a.shape[1]]|=binary_dilation(a,iterations=10);break
    os.makedirs('tex/scratch',exist_ok=True);canvas.convert('RGB').save(f'tex/scratch/{k}.png');print(k)
