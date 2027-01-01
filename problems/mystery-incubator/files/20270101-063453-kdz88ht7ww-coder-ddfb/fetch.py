"""Run python fetch.py with Pillow and curl. Yale manifest subset embedded below."""
import csv, hashlib, subprocess, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from PIL import Image, ImageDraw

manifest = "https://collections.library.yale.edu/manifests/2002046"
# page, Yale IIIF identifier, canvas width and height
pages = [
    ('2r', '1006078', 2691, 3770),
    ('2v', '1006079', 2771, 3797),
    ('3r', '1006080', 2691, 3770),
    ('3v', '1006081', 2762, 3797),
    ('6r', '1006086', 2662, 3727),
    ('6v', '1006087', 2753, 3797),
    ('7r', '1006088', 2656, 3721),
    ('7v', '1006089', 2806, 3797),
    ('9r', '1006092', 2691, 3737),
    ('9v', '1006093', 2812, 3797),
    ('10r', '1006094', 2691, 3739),
    ('10v', '1006095', 2839, 3797),
    ('11r', '1006096', 2672, 3744),
    ('11v', '1006097', 2825, 3775),
    ('14r', '1006100', 2662, 3739),
    ('14v', '1006101', 2812, 3772),
    ('15r', '1006102', 2648, 3729),
    ('15v', '1006103', 2835, 3776),
    ('16r', '1006104', 2658, 3758),
    ('16v', '1006105', 2840, 3793),
    ('17r', '1006106', 2649, 3743),
    ('17v', '1006107', 2843, 3775),
    ('18r', '1006108', 2649, 3743),
    ('18v', '1006109', 2846, 3781),
    ('19r', '1006110', 2649, 3743),
    ('19v', '1006111', 2849, 3769),
    ('22r', '1006116', 2649, 3743),
    ('22v', '1006117', 2849, 3795),
    ('23r', '1006118', 2650, 3705),
    ('23v', '1006119', 2849, 3780),
    ('24r', '1006120', 2688, 3719),
    ('24v', '1006121', 2864, 3771),
    ('25r', '1006122', 2709, 3743),
    ('25v', '1006123', 2863, 3769),
    ('27r', '1006126', 2708, 3743),
    ('27v', '1006127', 2849, 3769),
    ('30r', '1006132', 2742, 3743),
    ('30v', '1006133', 2849, 3769),
    ('32r', '1006136', 2734, 3731),
    ('32v', '1006137', 2849, 3769),
    ('49r', '1006170', 2837, 3762),
    ('49v', '1006171', 2935, 3769),
    ('51r', '1006174', 2835, 3764),
    ('51v', '1006175', 2927, 3769),
    ('54r', '1006180', 2793, 3718),
    ('54v', '1006181', 2999, 3769),
    ('56r', '1006184', 2793, 3707),
    ('56v', '1006185', 2979, 3769),
]

def fetch(page):
    f, oid, w, h = page
    url = f"https://collections.library.yale.edu/iiif/2/{oid}/full/800,/0/default.jpg"
    dest = Path(f+".jpg")
    tmp = dest.with_suffix(".part")
    for attempt in range(5):
        try:
            src = dest if attempt == 0 and dest.exists() else tmp
            if src == tmp:
                subprocess.run(["curl","-fsSL","--max-time","18",url,"-o",str(tmp)],check=True)
            with Image.open(src) as im:
                im.load()
                if im.format != "JPEG" or im.width != 800 or abs(im.height-800*h/w)>=2:
                    raise ValueError(im.size)
                size = im.size
            if src == tmp:
                tmp.replace(dest)
            print(f, size, flush=True)
            return f,url,hashlib.sha256(dest.read_bytes()).hexdigest(),*size
        except Exception as err:
            print(f,err,flush=True)
            tmp.unlink(missing_ok=True)
            if attempt == 4:
                return None
            time.sleep(attempt+1)

if __name__ == "__main__":
    with ThreadPoolExecutor(8) as pool:
        rows = list(pool.map(fetch,pages))
    with open("sources.csv","w",newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["page","url","sha256","width","height","tile"])
        tiles = {r[0]:i for i,r in enumerate(sorted(filter(None,rows),key=lambda r:r[2]),1)}
        writer.writerows((*row,tiles[row[0]]) for row in rows if row)
    if None in rows:
        raise SystemExit("Incomplete download. Run again to retry.")
    ordered = sorted(rows,key=lambda row:row[2])
    sheet = Image.new("RGB",(8*160,6*222),"#25282c")
    draw = ImageDraw.Draw(sheet)
    for i,row in enumerate(ordered):
        x,y = i%8*160,i//8*222
        with Image.open(row[0]+".jpg") as im:
            im.thumbnail((144,196),Image.Resampling.LANCZOS)
            sheet.paste(im,(x+(160-im.width)//2,y+4+(196-im.height)//2))
        draw.text((x+74,y+203),f"{i+1:02}",fill="white")
    sheet.save("contact.png")

