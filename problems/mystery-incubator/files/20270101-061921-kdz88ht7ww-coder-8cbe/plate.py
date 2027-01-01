from PIL import Image,ImageDraw,ImageFont
m=Image.new("RGB",(3*472,1170),"#222222")
d=ImageDraw.Draw(m)
for j,i in enumerate([78,81,83]):
 for mode in [0,1]:
  center=j*472+mode*236+118
  names=[str(i)+'v',str(i+1)+'r']
  if mode:names=names[::-1]
  for k,name in enumerate(names):
   im=Image.open(name+'.jpg')
   im=im.crop((715,0,800,im.height) if name.endswith('v') else (0,0,85,im.height))
   if mode:im=im.transpose(Image.Transpose.FLIP_LEFT_RIGHT)
   left=center-86 if k==0 else center+1
   m.paste(im,(left,60))
   d.text((left,1),name+(' flip' if mode else ' orig'),fill='white',font=ImageFont.load_default(size=15))
   for x in [0,15,35,65,85]:
    mark=center-1-x if k==0 else center+1+x
    d.line((mark,40,mark,59),fill='yellow')
    d.text((mark,22 if x!=0 else 40),str(x),anchor='mt',fill='yellow')
  for y in range(0,1090,25):
   d.line((center-91,60+y,center-87,60+y),fill='yellow')
   d.line((center+86,60+y,center+90,60+y),fill='yellow')
   if y%100==0:d.text((center-92,60+y),str(y),anchor='rm',fill='white')
m.save('verification.png')
