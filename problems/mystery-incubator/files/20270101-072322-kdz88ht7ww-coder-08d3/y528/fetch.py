"""Run python fetch.py here with Pillow and curl. Delete yale.json to refresh labels."""
import csv, hashlib, json, subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from PIL import Image

def download(url, path):
    tmp = path.with_suffix('.part')
    subprocess.run(['curl','-fLsS','--retry','3','--max-time','60',url,'-o',str(tmp)],check=True)
    tmp.replace(path)

manifest = Path('yale.json')
if not manifest.exists():
    download('https://collections.library.yale.edu/manifests/2002046', manifest)
pages = [f'{n}{s}' for n in range(33,57) for s in 'rv']
urls = {}
for canvas in json.loads(manifest.read_bytes())['items']:
    page = canvas['label']['none'][0]
    if page not in pages:
        continue
    service = canvas['items'][0]['items'][0]['body']['service'][0]['@id']
    if page in urls or service != 'https://collections.library.yale.edu/iiif/2/'+canvas['id'].split('/')[-1]:
        raise ValueError(page)
    urls[page] = service+'/full/800,/0/default.jpg'
if list(urls) != pages or len(set(urls.values())) != 48:
    raise ValueError('Unexpected Yale labels or duplicate image services')

out = Path('sources.csv')
bundle = Path('../bundle521/sources.csv')
expected = {}
for file in (bundle,out):
    if file.exists():
        with file.open(newline='') as f:
            for row in csv.DictReader(f):
                p = row['page']
                if p in urls:
                    if row['url'] != urls[p] or expected.setdefault(p,row['sha256']) != row['sha256']:
                        raise ValueError(p)

def fetch(p):
    path = Path(p+'.jpg')
    if not path.exists():
        download(urls[p],path)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != expected.get(p,digest):
        raise ValueError('Hash mismatch '+p)
    with Image.open(path) as im:
        im.load()
        if im.format != 'JPEG' or im.width != 800:
            raise ValueError(p)
        return p,urls[p],digest,im.width,im.height

with ThreadPoolExecutor(8) as pool:
    rows = list(pool.map(fetch,pages))
if len({r[2] for r in rows}) != 48:
    raise ValueError('Duplicate images')
with out.open('w',newline='') as f:
    writer = csv.writer(f)
    writer.writerow(['page','url','sha256','width','height'])
    writer.writerows(rows)
print('Verified 48 distinct 800 px JPEGs and Yale labels,',len(expected),'reference hashes')
