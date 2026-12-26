# 宽双星：深空里两颗相隔很远、颜色相近的亮星（一对宽双星），右边那颗旁边贴着一颗很暗的伴星
# 用 numpy 直接生成画面；大小、亮度和距离都不按比例
import sys,os,numpy as np
from PIL import Image,ImageFilter
out=sys.argv[sys.argv.index('--out')+1] if '--out' in sys.argv else 'out';os.makedirs(out,exist_ok=True)
W,H=1536,1024;R=np.random.default_rng(11);img=np.zeros((H,W,3))
yy,xx=np.mgrid[0:H,0:W]
# 银河尘带：倾斜的低频噪声
def fbm(s,o=5):
    z=np.zeros((H,W))
    for k in range(o):
        f=2**k;n=R.normal(size=(int(H/s*f)+2,int(W/s*f)+2));N=np.asarray(Image.fromarray(n.astype(np.float32)).resize((W,H),Image.BICUBIC));z+=N/f
    return z
band=np.exp(-((yy-H*.62-(xx-W/2)*.28)/(H*.28))**2);neb=np.clip(fbm(260),0,None)*band
img+=neb[...,None]*np.array([.030,.026,.034])+band[...,None]*np.array([.010,.010,.016])
dust=np.clip(fbm(120),0,None)*band;img*=(1-.5*np.clip(dust,0,1))[...,None]
def star(x,y,f,col,sig=1.0,spike=0,glow=.04):
    r2=(xx-x)**2+(yy-y)**2;m=r2<(60+spike+(120 if glow>.05 else 0))**2
    core=f*np.exp(-r2[m]/(2*sig**2));halo=f*glow*np.exp(-np.sqrt(r2[m])/(3*sig+1))
    v=core+halo
    if spike:
        dx,dy=np.abs(xx[m]-x),np.abs(yy[m]-y);v+=f*.02*(np.exp(-dy/1.0)*np.exp(-dx/spike)+np.exp(-dx/1.0)*np.exp(-dy/spike))
    img[m]+=v[:,None]*np.array(col)
temps=[(1,.82,.62),(1,.93,.84),(.86,.92,1),(1,.97,.94),(.78,.86,1)]
n=3000
xs=R.uniform(0,W,n);ys=R.uniform(0,H,n);fl=.12*R.pareto(1.6,n)+.02
dens=np.exp(-((ys-H*.62-(xs-W/2)*.28)/(H*.3))**2);keep=R.random(n)<.35+.65*dens
clear=np.hypot(xs-W*.70,ys-H*.58)>70
for x,y,f in zip(xs[keep&clear],ys[keep&clear],np.minimum(fl[keep&clear],1.6)):star(x,y,f,temps[R.integers(5)],.7+.3*min(f,1))
A=(W*.30,H*.40);B=(W*.70,H*.58);col=(1,.9,.74)
star(*A,9,col,2.0,34,.25);star(*B,8,col,2.0,32,.25)
star(B[0]+19,B[1]-12,1.1,(1,.62,.45),1.0)   # 暗伴星：贴在 B 旁边
img=1-np.exp(-img*1.6)            # 柔和高光压缩
img+=R.normal(0,.012,img.shape)   # 颗粒
im=Image.fromarray((np.clip(img,0,1)**(1/1.15)*255).astype(np.uint8))
im.save(os.path.join(out,'wide-binaries.png'));print('RENDERED',os.path.join(out,'wide-binaries.png'))
