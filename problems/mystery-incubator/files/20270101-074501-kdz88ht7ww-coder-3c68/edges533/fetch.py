"""Optional public image retrieval. Run from this folder."""
import csv
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from urllib.request import urlopen

from PIL import Image


def download(url):
    with urlopen(url, timeout=45) as response:
        return response.read()


def assemble(pattern, size):
    canvas = Image.new('RGB', size)
    for y in range(0, size[1], 256):
        for x in range(0, size[0], 256):
            url = pattern.format(row=y // 256, column=x // 256)
            with Image.open(BytesIO(download(url))) as tile:
                if tile.format != 'WEBP' or tile.size != (256, 256):
                    raise ValueError(f'Unexpected tile for {url}')
                canvas.paste(tile.convert('RGB'), (x, y))
    buf = BytesIO()
    canvas.save(buf, format='PNG', compress_level=2)
    return buf.getvalue()


def fetch(record):
    path = Path(record['path'])
    size = int(record['width']), int(record['height'])
    pattern = record['url_pattern']
    cached = path.exists()
    if cached:
        data = path.read_bytes()
    elif record['scan'] == 'D':
        data = assemble(pattern, size)
    else:
        data = download(pattern)
    with Image.open(BytesIO(data)) as im:
        if im.size != size:
            raise ValueError(f'Unexpected dimensions for {path}')
        im.load()
    if sha256(data).hexdigest() != record['sha256']:
        print(f'Warning: different file hash for {path}')
    if not cached:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open('xb') as out:
            out.write(data)


if __name__ == '__main__':
    with open('sources.csv', newline='', encoding='utf8') as stream:
        for record in csv.DictReader(stream):
            fetch(record)
