"""Run python bands.py SCAN_DIRECTORY > bands.json. Requires NumPy and Pillow."""
import csv, hashlib, itertools, json
from pathlib import Path
from PIL import Image
import numpy as np

BANDS = {'0-5':(0,40), '5-10':(40,80), '10-20':(80,160)}
GROUPS = {'all':[75,76,77,78,79], 'no_center':[75,76,77,78],
          'no_center_or_published':[75,77]}


def table(file):
    with file.open(encoding='utf-8-sig', newline='') as f:
        data = list(csv.DictReader(f))
    indexed = {r['page']:r for r in data}
    assert len(data)==20 and set(indexed)=={str(i)+s for i in range(75,85) for s in 'rv'}
    return indexed


def profiles(folder,relative):
    crops, sources = table(folder/'crop.csv'), table(folder/'sources.csv')
    checks, density = {}, {}
    for name,row in crops.items():
        lo,hi,offset = (int(row[k]) for k in ('min_crease_px','max_crease_px','trim_px'))
        assert 0 <= lo <= hi and offset == hi+4 and offset+160 <= 800
        file = folder/(name+'.jpg')
        assert hashlib.sha256(file.read_bytes()).hexdigest()==sources[name]['sha256']
        with Image.open(file) as im:
            assert im.width == 800 and im.height >= 200
            rgb = np.array(im.convert('RGB'), dtype=np.int16)
        if name.endswith('v'):
            rgb = rgb[:,::-1,:]
        r,g,b = rgb.transpose(2,0,1)
        mask = np.maximum(g,b)-r >= 20
        rg,rb = np.median(r-g),np.median(r-b)
        if relative:
            mask = ((rg-(r-g) >= 20) | (rb-(r-b) >= 30)) & (r+g+b >= 150)
        groups = np.arange(len(mask))*200//len(mask)
        checks[name] = dict(height=len(mask),trim_px=offset,median_rg=rg,median_rb=rb,counts={})
        for band,(start,end) in BANDS.items():
            selected = mask[:,offset+start:offset+end]
            assert selected.shape[1]==end-start
            checks[name]['counts'][band] = int(selected.sum())
            density[name,band] = np.bincount(groups,selected.mean(axis=1))/np.bincount(groups)
    return checks,density


def cosine(a,b):
    norm = np.linalg.norm(a)*np.linalg.norm(b)
    return float(a@b/norm) if norm else 0.0


def test(scores,early,faces):
    # Partner j supplies both its recto and its verso. First permutation is physical.
    totals = [sum(scores[str(i)+'-'+str(j)][face] for i,j in zip(early,partners)
                  for face in faces)
              for partners in itertools.permutations([159-i for i in early])]
    real = totals[0]
    return dict(observed=real,mean=sum(totals)/len(totals),n=len(totals),
                at_least=sum(x>=real-1e-12 for x in totals),
                ties=sum(abs(x-real)<=1e-12 for x in totals),maximum=max(totals))


def run(folder,relative=False):
    checks,density = profiles(folder,relative)
    out = dict(relative=relative,checks=checks,results={})
    for width in (1,11):
        for band in BANDS:
            profile = {name:np.convolve(density[name,band],np.ones(width)/width,'same')
                       for name in checks}
            scores = {}
            for i in range(75,80):
                for j in range(80,85):
                    scores[f'{i}-{j}'] = dict(
                        inner=cosine(profile[f'{i}v'],profile[f'{j}r']),
                        outer=cosine(profile[f'{j}v'],profile[f'{i}r']))
            tests = {name:{'both':test(scores,early,['inner','outer']),
                           'inner':test(scores,early,['inner']),
                           'outer':test(scores,early,['outer'])}
                     for name,early in GROUPS.items()}
            facing = {f'{i}v-{i+1}r':cosine(profile[f'{i}v'],profile[f'{i+1}r'])
                      for i in range(75,84)}
            no_center = sum(v for k,v in facing.items() if k!='79v-80r')/8
            out['results'][f'{band}_w{width}'] = dict(tests=tests,pairs=scores,
                facing=facing, facing_no_center_mean=no_center)
    return out


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('directory',type=Path)
    parser.add_argument('--relative',action='store_true')
    args = parser.parse_args()
    print(json.dumps(run(args.directory,args.relative),indent=2))
