"""数字化 Tacconi et al., JACS 2026, 148, 1106 出版版第 4 页（期刊页 1109）图 4a 的从头算点。
用法：python -I dig2.py 论文.pdf   （自行从出版版获取 PDF；本附件不含论文图片）
裁剪区域：PDF 第 4 页 rect(140,268,310,420) pt，300 dpi。坐标标定：x 轴 0 K 与 250 K 刻度在 156/648 px，
y=0 在 532 px、y=20 刻度在 43 px（由刻度线检测得到）。点被拟合曲线穿过，故先填洞再做 7x7 开运算。
2、5、10 K 三点重叠为一个块，报告为其合并质心。"""
import sys, io, numpy as np
from PIL import Image
from scipy import ndimage
import pymupdf
d=pymupdf.open(sys.argv[1]); pix=d[3].get_pixmap(dpi=300, clip=pymupdf.Rect(140,268,310,420))
a=np.asarray(Image.open(io.BytesIO(pix.tobytes('png'))).convert('RGB')).astype(int)
R,G,B=a[...,0],a[...,1],a[...,2]
x0,pxK=156.0,(648.0-156.0)/250.0
y0=532.0; pxU=(532.0-43.0)/20.0   # y=0 row, 20 tick row
masks={'x':(R>200)&(R-G>40)&(abs(G-B)<30),
       'y':(G>R+30)&(G>B+30),
       'z':(B>R+40)&(B>G+20)}
for k,m in masks.items():
  m=ndimage.binary_fill_holes(m)
  m=ndimage.binary_opening(m,structure=np.ones((7,7),bool))
  lab,n=ndimage.label(m)
  res=[]
  for i in range(1,n+1):
    ys,xs=np.nonzero(lab==i)
    if 240<(xs.mean()-x0)/pxK<255: continue  # 图例符号
    T=(xs.mean()-x0)/pxK; v=(y0-ys.mean())/pxU
    w=xs.max()-xs.min()+1
    res.append((round(T,1),round(v,2),int(w),len(ys)))
  res.sort(); print(k,res)
