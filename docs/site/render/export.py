# 把 render/out/final 的课题主图和 render/tex/scratch 的计算工具草稿压成 WebP，放进 ../art/
# 研究方法卡片的正式图在 render/out/method-final，同样处理后放进 ../art/method/
import os,glob
from PIL import Image
R=os.path.dirname(os.path.abspath(__file__));S=os.path.join(R,'..','art')
def save(src,dst,box,q):
    os.makedirs(os.path.dirname(dst),exist_ok=True);im=Image.open(src).convert('RGB');im.thumbnail(box,Image.LANCZOS);im.save(dst,'WEBP',quality=q,method=6);print(os.path.relpath(dst,S),os.path.getsize(dst)//1024,'KB')
for f in glob.glob(os.path.join(R,'out','final','*.png')):save(f,os.path.join(S,'photo',os.path.basename(f)[:-4]+'.webp'),(1200,800),82)
for f in glob.glob(os.path.join(R,'out','method-final','*.png')):save(f,os.path.join(S,'method',os.path.basename(f)[:-4]+'.webp'),(1200,750),82)
for f in glob.glob(os.path.join(R,'tex','scratch','t-*.png')):save(f,os.path.join(S,'formula',os.path.basename(f)[:-4]+'.webp'),(1200,750),88)
