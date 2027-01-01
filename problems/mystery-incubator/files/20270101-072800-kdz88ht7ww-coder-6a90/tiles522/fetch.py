"""Run from this folder with Python 3, requests and Pillow."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from hashlib import sha256
from io import BytesIO
import threading, time
import requests
from PIL import Image

import re
viewer = 'https://www.jasondavies.com/voynich/app.min.js'
js = Path('app.min.js')
if not js.exists():
    response = requests.get(viewer, timeout=30)
    response.raise_for_status()
    js.write_bytes(response.content)
dims = {f:(int(w),int(h)) for f,w,h in re.findall(r'\bf(\d+[rv]):\[(\d+),(\d+)\]',Path('app.min.js').read_text(encoding='utf8'))}
faces = {p.stem:dims[p.stem] for p in sorted(Path('../combined521').glob('*.jpg'))}
assert len(faces)==70
assert all(4096 < max(w,h) <= 8192 for w,h in faces.values())
jobs = [(f,y,x) for f,(w,h) in faces.items() for y in range((h+2047)//2048) for x in range((w+2047)//2048)]
print(len(jobs),flush=True)
local = threading.local()

def fetch(job):
    f,y,x = job
    key = f'f{f}/2/{y}/{x}.webp'
    url = 'https://voynich.jasondavies.com/' + key
    path = Path('tiles') / key
    if not hasattr(local,'session'):
        local.session = requests.Session()
    for attempt in range(4):
        try:
            if path.exists():
                data = path.read_bytes()
            else:
                r = local.session.get(url,timeout=12)
                r.raise_for_status()
                data = r.content
            with Image.open(BytesIO(data)) as im:
                im.load()
                assert im.format == 'WEBP' and im.size == (256,256)
            if not path.exists():
                path.parent.mkdir(parents=True,exist_ok=True)
                path.write_bytes(data)
            return (path,url)
        except Exception as err:
            print(key,repr(err),flush=True)
            if attempt == 3:
                raise
            time.sleep(1+attempt)

if __name__ == '__main__':
    with ThreadPoolExecutor(18) as pool:
        records = list(pool.map(fetch,jobs))
    with open('manifest.tsv','w',encoding='utf-8',newline='') as fh:
        def row(path,source,*metadata):
            data = path.read_bytes()
            print(path.as_posix(),len(data),sha256(data).hexdigest(),source,*metadata,sep='\t',file=fh)
        print('path','bytes','sha256','source','face','zoom','width','height','full_width','full_height',sep='\t',file=fh)
        row(js,viewer,*(['']*6))
        for f,(w,h) in faces.items():
            size = ((w+7)//8,(h+7)//8)
            canvas = Image.new('RGB',size)
            for (face,y,x),(path,url) in zip(jobs,records):
                if face != f:
                    continue
                with Image.open(path) as tile:
                    canvas.paste(tile,(256*x,256*y))
                row(path,url,'f'+f,2,256,256,w,h)
            out = Path(f'f{f}.png')
            canvas.save(out,compress_level=2)
            with Image.open(out) as check:
                assert check.size == size and check.tobytes() == canvas.tobytes()
            row(out,f'tiles/f{f}/2/*/*.webp','f'+f,2,*size,w,h)
    print(len(faces),'faces',len(records),'tiles')
