"""python test.py --yale-only or python test.py for all four sets.
Requires NumPy and Pillow. Paths resolve relative to this script.
The Yale cohort fixes the candidates in all four sets. All rows are recto
anchors, including vr (verso supplies the green map). Higher scores win.
maps, corr and mean are copied unchanged from bundle521/raw.py.
"""
import argparse
import csv

from pathlib import Path
import numpy as np
from PIL import Image

def maps(path):
    with Image.open(path) as im:
        w,h = im.size
        x,y = round(w*.1),round(h*.1)
        pixels = np.asarray(im.crop((x,y,w-x,h-y)).convert('RGB'))
    out = np.full((3,16,16),np.nan)
    rows,cols = [np.linspace(0,n,17,dtype=int) for n in pixels.shape[:2]]
    for i,(a,b) in enumerate(zip(rows,rows[1:])):
        for j,(c,d) in enumerate(zip(cols,cols[1:])):
            rgb = pixels[a:b,c:d].reshape(-1,3).astype(np.int16)
            if not len(rgb):
                continue
            r,g,blue = rgb.T
            mask = (g>r) & (g>blue+10)
            out[0,i,j] = mask.mean()
            r,g,blue = rgb[~mask].T
            light = .299*r + .587*g + .114*blue
            total = r+g+blue
            for k,t in enumerate((130,180),1):
                sample = light[total>3*t]
                if sample.size:
                    out[k,i,j] = np.median(sample)
    return out

def corr(source,target):
    ok = np.isfinite(source) & np.isfinite(target)
    x,y = source[ok],target[ok]
    if len(x)<2 or np.ptp(x)==0 or np.ptp(y)==0:
        return np.nan
    return -np.corrcoef(x,y)[0,1]

def mean(values):
    finite = values[np.isfinite(values)]
    return finite.mean() if finite.size else np.nan

ROOT = Path(__file__).resolve().parent
MODES = {
    'horizontal': lambda x: x[..., ::-1],
    'direct': lambda x: x,
    'vertical': lambda x: x[..., ::-1, :],
    '180': lambda x: x[..., ::-1, ::-1],
}


def save(folder, name, rows):
    with (folder / name).open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def evaluate(recto, verso, leaves, data):
    n = len(leaves)
    scores, ranks, summaries = [], [], []
    for k, t in enumerate((130, 180), 1):
        missing = np.isnan(data[:, :, k]).sum()
        for mode, transform in MODES.items():
            src = transform(data[:, :, 0])
            rv, vr = np.empty((2, n, n))
            for i, j in np.ndindex(n, n):
                rv[i,j] = corr(src[i,0],data[j,1,k])
                vr[i,j] = corr(src[j,1],data[i,0,k])
            for direction, matrix in [('rv',rv),('vr',vr),('both',(rv+vr)/2)]:
                key = dict(recto=recto, verso=verso, threshold=t, mode=mode,
                           direction=direction)
                for i, vals in enumerate(matrix):
                    for j, z in enumerate(vals):
                        rank = (1+sum(vals>z)+(sum(vals==z)-1)/2 if np.isfinite(z) else np.nan)
                        scores.append(dict(**key, leaf_r=leaves[i], leaf_v=leaves[j],
                                           score=z, rank=rank))
                        if i == j:
                            ranks.append(dict(**key, leaf=leaves[i],
                                candidates=np.isfinite(vals).sum(), rank=rank, matched=z,
                                decoy_mean=mean(np.delete(vals,i)), all_mean=mean(vals)))
                block = ranks[-n:]
                def avg(field):
                    return mean(np.array([r[field] for r in block]))
                summaries.append(dict(**key, leaves=n, missing_cells=missing,
                    finite_scores=np.isfinite(matrix).sum(),
                    finite_matches=sum(np.isfinite(r['matched']) for r in block),
                    matched_mean=avg('matched'), decoy_mean=avg('decoy_mean'),
                    mean_rank=avg('rank'), top1=sum(r['rank']==1 for r in block),
                    top5=sum(r['rank']<=5 for r in block),
                    above_decoy=sum(r['matched']>r['decoy_mean'] for r in block)))
    return scores, ranks, summaries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--yale-only', action='store_true')
    args = parser.parse_args()
    yale = ROOT.parent / 'combined521'
    davies = ROOT.parent / 'tiles522'
    ids = {s:{p.stem[:-1] for p in yale.glob('*'+s+'.jpg')} for s in 'rv'}
    if not ids['r'] or ids['r'] != ids['v']:
        parser.error('Expected matched <leaf>r.jpg and <leaf>v.jpg in ../combined521')
    leaves = sorted(ids['r'], key=lambda z:(len(z),z))
    sources = {'Yale': (yale, '', '.jpg')}
    if not args.yale_only:
        sources['Davies'] = (davies, 'f', '.png')
    paths = {(name,s): [folder / (prefix+leaf+s+ext) for leaf in leaves]
             for name,(folder,prefix,ext) in sources.items() for s in 'rv'}
    missing = [p.name for group in paths.values() for p in group if not p.is_file()]
    if missing:
        parser.error('Missing images: ' + ', '.join(missing))
    images = {key: np.array([maps(p) for p in group]) for key,group in paths.items()}
    pairs = [('Yale','Yale')]
    if not args.yale_only:
        pairs += [('Davies','Davies'), ('Yale','Davies'), ('Davies','Yale')]
    folder = ROOT / ('yale' if args.yale_only else 'full')
    folder.mkdir(exist_ok=True)
    totals = [[], [], []]
    for r,v in pairs:
        data = np.stack([images[r,'r'], images[v,'v']], axis=1)
        for rows, part in zip(totals, evaluate(r,v,leaves,data)):
            rows.extend(part)
        print(r, 'r /', v, 'v complete', flush=True)
    for name, rows in zip(('scores.csv','ranks.csv','summary.csv'), totals):
        save(folder, name, rows)
        print(folder.name + '/' + name, len(rows), 'rows')


if __name__ == '__main__':
    main()
