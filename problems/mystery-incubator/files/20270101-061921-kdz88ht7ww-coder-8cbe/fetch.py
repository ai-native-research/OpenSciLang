import json,subprocess,concurrent.futures as cf,hashlib,csv
from pathlib import Path
from PIL import Image
manifest="https://collections.library.yale.edu/manifests/2002046"
if not Path("manifest.json").exists():subprocess.run(["curl","-fLs",manifest,"-o","manifest.json"],check=True)
a=json.load(open("manifest.json"))["items"]
def fetch(x):
 f=x['label']['none'][0]
 assert x['metadata'][1]['value']['none'][0]==f
 src=x['items'][0]['items'][0]['body']['id'].replace('full/full','full/800,')
 file=Path(f+'.jpg')
 if not file.exists():subprocess.run(["curl","-fLsS","--max-time","25","--retry","1",src,"-o",str(file)],check=True)
 im=Image.open(file)
 print(f,im.size,flush=True)
 assert im.width==800 and abs(im.height-800*x['height']/x['width'])<2
 im.verify()
 return f,src,hashlib.sha256(file.read_bytes()).hexdigest()
pages=a[134:154]
assert [x['label']['none'][0] for x in pages]==[str(i)+s for i in range(75,85) for s in 'rv']
with cf.ThreadPoolExecutor(6) as pool:
 rows=list(pool.map(fetch,pages))
with open('sources.csv','w',newline='') as out:
 w=csv.writer(out);w.writerow(['page','url','sha256']);w.writerows(rows)
