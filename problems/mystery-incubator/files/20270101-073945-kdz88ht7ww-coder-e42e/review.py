from scan import *
targets=[(410,60,670,300),(40,38,460,318),(60,80,490,320)]
def mirror(i,poly):
    h=read(src[i]).height
    k=read(dst[i]).height
    return [(799-x,round(y*(k-1)/(h-1))) for x,y in poly]
for i,p in enumerate(dst):
    im=read(p)
    d=ImageDraw.Draw(im)
    for j,poly in enumerate(polygons(i),1):
        m=mirror(i,poly)
        d.polygon(m,outline='magenta')
        print(p,j,tuple(round(sum(a)/len(a)) for a in zip(*m)))
    b=targets[i]
    im.crop(b).resize(((b[2]-b[0])*3,(b[3]-b[1])*3)).save('m'+p+'.png')
    im=Image.open('../d528/'+p+'.png')
    im.crop((0,0,im.width,230)).resize((1100,460)).save('d'+p+'.png')
zoom('40r',(0,0,135,300))
import csv
import numpy as np
from PIL import ImageOps
with open('coordinates.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['source','id','source_xy','recipient','mirror_xy'])
    for i,p in enumerate(src):
        zoom(p,boxes[i])
        zoom(dst[i],targets[i])
        for j,poly in enumerate(polygons(i),1):
            w.writerow([p,j,poly,dst[i],mirror(i,poly)])
zoom('39v',(680,60,800,300))
zoom('48v',(380,200,540,300))
# fixed-size visual comparisons; controls chosen visually after inspection
rows=[(0,(747,128,790,195),(-44,0)),(1,(143,198,209,249),(0,52)),(2,(407,233,479,277),(-75,0))]
panel=Image.new('RGB',(960,855),'white')
draw=ImageDraw.Draw(panel)
for row,(i,b,(dx,dy)) in enumerate(rows):
    r=read(dst[i])
    s=ImageOps.mirror(read(src[i]).resize(r.size))
    ctrl=(b[0]+dx,b[1]+dy,b[2]+dx,b[3]+dy)
    for col,(a,box,label) in enumerate([(s,b,src[i]+' reflected'),(r,b,dst[i]+' target'),(r,ctrl,dst[i]+' comparison')]):
        crop=a.crop(box)
        print(label,box,np.percentile(np.asarray(crop.convert('L')),[5,50]))
        x=320*col+10;y=285*row
        draw.text((x,y),label+' '+str(box),'black')
        panel.paste(crop.resize((crop.width*4,crop.height*4)),(x,y+16))
panel.save('comparison.png')
