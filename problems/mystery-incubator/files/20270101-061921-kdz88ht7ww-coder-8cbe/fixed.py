from PIL import Image
import csv,math,itertools
# Each source is the 800-pixel-wide derivative downloaded by fetch.py.
def profile(page,trim):
 im=Image.open(page+'.jpg').convert('RGB')
 assert im.width==800
 x=trim if page.endswith('r') else 760-trim
 strip=im.crop((x,0,x+40,im.height))
 bins=[0]*200
 for y in range(im.height):
  for i in range(40):
   r,g,b=strip.getpixel((i,y))
   if max(g,b)-r>=20:bins[200*y//im.height]+=1
 return bins
def cosine(a,b):
 n=math.hypot(*a)*math.hypot(*b)
 return sum(i*j for i,j in zip(a,b))/n if n else 0
def run(t):
 p={str(i)+side:profile(str(i)+side,t) for i in range(75,85) for side in 'rv'}
 def score(i,j):return cosine(p[str(i)+'v'],p[str(j)+'r'])
 def faces(late):
  return [(u,v) for a,b in zip(range(75,80),late) for u,v in ((a,b),(b,a))]
 def mean(pairs):return math.fsum(score(i,j) for i,j in pairs)/len(pairs)
 current=[(i,i+1) for i in range(75,84)]
 true=faces(range(84,79,-1))
 null=[mean(faces(z)) for z in itertools.permutations(range(80,85))]
 obs=mean(true)
 print(t, 'blank pages', [k for k,v in p.items() if not any(v)],'blank fraction',sum(not any(v) for v in p.values())/20,'present',mean(current),'true',obs,'null',math.fsum(null)/120,'tail',sum(x>=obs-1e-12 for x in null),'78v-81r',score(78,81))
 for group,pairs in [('opening',current),('face',true)]:
  print(group,[round(score(i,j),4) for i,j in pairs])
  for i,j in pairs:
   a,b=str(i)+'v',str(j)+'r'
   yield t,group,a,b,sum(p[a]),sum(p[b]),score(i,j)
if __name__=='__main__':
 with open('fixed.csv','w',newline='') as out:
  writer=csv.writer(out)
  writer.writerow(['trim','group','left','right','left_pixels','right_pixels','cosine'])
  for t in [0,25,50,60]:writer.writerows(run(t))
