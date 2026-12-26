# 从 7b9lf.jpg 的九块拓片裁出：骨片轮廓掩膜与刻痕高度图（拓片：黑=骨面，白=刻痕或空白）
import sys,os,numpy as np
from PIL import Image,ImageFilter
src=sys.argv[1];out=sys.argv[2];os.makedirs(out,exist_ok=True)
im=np.asarray(Image.open(src).convert('L'),float)
boxes=[(4+188*c,4) for c in range(6)]+[(4+188*c,218) for c in range(3)]
rng=np.random.default_rng(5)
for k,(x,y) in enumerate(boxes):
    t=im[y:y+180,x:x+180];T=Image.fromarray(t.astype(np.uint8)).resize((360,360),Image.LANCZOS);t=np.asarray(T,float)
    dark=(t<120)
    D=Image.fromarray((dark*255).astype(np.uint8)).filter(ImageFilter.MaxFilter(15)).filter(ImageFilter.MinFilter(15)).filter(ImageFilter.MinFilter(5))
    m=np.asarray(D)>128
    # 不规则外缘：在画框边缘加一圈噪声，避免方块
    yy,xx=np.mgrid[0:360,0:360]/359*2-1;ang=np.arctan2(yy,xx);r=np.hypot(xx,yy)
    edge=.86+.07*np.sin(3*ang+rng.uniform(0,6))+.05*np.sin(7*ang+rng.uniform(0,6))+.03*np.sin(13*ang+rng.uniform(0,6))
    lim=np.maximum(np.abs(xx),np.abs(yy))*.55+r*.45
    m&=lim<edge
    from scipy.ndimage import binary_fill_holes,binary_opening;m=binary_fill_holes(m);m=binary_opening(m,iterations=3)
    groove=(t>150)&m
    G=Image.fromarray((groove*255).astype(np.uint8)).filter(ImageFilter.GaussianBlur(1.2))
    Image.fromarray((m*255).astype(np.uint8)).save(f'{out}/m{k}.png');G.save(f'{out}/g{k}.png')
print('ok',len(boxes))
