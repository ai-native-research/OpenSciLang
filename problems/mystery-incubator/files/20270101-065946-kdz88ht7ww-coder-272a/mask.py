"""Run python -B mask.py beside test.py. Inputs in sibling combined521 and tiles522.
Cells: native, common4 per face, or 130 values on that source's 180 support.
Candidate scopes follow audit.py, intersecting all six native/masked and four
common4 matrices separately for each fixed green source. Missing pairs count
nonfinite scores before scope filtering; excluded counts finite pairs removed.
"""
import csv
from pathlib import Path
import numpy as np
from test import maps, corr

HERE = Path(__file__).resolve().parent
Y, D = HERE.parent / 'combined521', HERE.parent / 'tiles522'
finite = np.isfinite


def save(name, rows):
    with (HERE / name).open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def extract(leaves):
    data = {}
    for src in 'YD':
        a = np.full((len(leaves), 2, 3, 16, 16), np.nan)
        for i, leaf in enumerate(leaves):
            for side, suffix in enumerate('rv'):
                face = leaf + suffix
                path = Y / (face+'.jpg') if src == 'Y' else D / ('f'+face+'.png')
                try:
                    a[i, side] = maps(path)
                except OSError:
                    print('Unavailable', path.name)
        data[src] = a
    return data


def variants(data):
    light = {(s,t): a[:,:,k] for s,a in data.items()
             for k,t in enumerate((130,180),1)}
    shared = finite(list(light.values())).all(axis=0)
    for (s,t), x in light.items():
        yield s,t,'native',x
        yield s,t,'common4',np.where(shared,x,np.nan)
        if t == 130:
            yield s,t,'mask180',np.where(finite(light[s,180]),x,np.nan)


def score(g,b):
    n = len(g)
    a = np.empty((n,n))
    for i,j in np.ndindex(n,n):
        a[i,j] = (corr(g[i,0],b[j,1]) + corr(g[j,1],b[i,0])) / 2
    return a


def main():
    leaves = sorted({p.stem[:-1] for p in Y.glob('*[rv].jpg')}, key=int)
    if not leaves:
        raise SystemExit('No images in ../combined521')
    data = extract(leaves)
    ranks, summary = [], []
    for src in 'YD':
        green = data[src][:,:,0,:,::-1]
        cases = list(variants(data))
        scores = [score(green,b) for _,_,_,b in cases]
        shared = finite(scores).all(axis=0)
        ok = shared.diagonal()
        common = shared & ok[:,None] & ok[None,:]
        for (s,t,mode,b),matrix in zip(cases,scores):
            for scope,keep in [('available',finite(matrix)),('common',common)]:
                key = dict(green=src,brightness=s,threshold=t,cells=mode,scope=scope)
                report(leaves,key,green,b,matrix,keep,ranks,summary)
    save('mask_ranks.csv',ranks)
    save('mask_summary.csv',summary)


def report(leaves,key,g,b,a,keep,ranks,summary):
    n = len(leaves)
    missing = ~finite(a)
    gm,bm = [(~finite(x)).sum(axis=(-2,-1)) for x in (g,b)]
    block = []
    for i,leaf in enumerate(leaves):
        vals = a[i,keep[i]]
        z = a[i,i] if keep[i,i] else np.nan
        rank = (1 + (vals>z).sum() + ((vals==z).sum()-1)/2
                if keep[i,i] else np.nan)
        row = dict(**key,recto=leaf+'r',green_missing_r=gm[i,0],
                   green_missing_v=gm[i,1],missing_r=bm[i,0],missing_v=bm[i,1],
                   missing_pairs=missing[i].sum(),excluded=n-len(vals)-missing[i].sum(),
                   candidates=len(vals),rank=rank,matched=z)
        ranks.append(row)
        if keep[i,i]:
            block.append(row)
    counts = [r['candidates'] for r in block]
    rr = np.array([r['rank'] for r in block])
    summary.append(dict(**key,leaves=n,green_missing_cells=gm.sum(),
        missing_cells=bm.sum(),missing_faces=(bm==256).sum(),
        missing_pairs=missing.sum(),excluded=a.size-missing.sum()-keep.sum(),
        missing_matches=missing.diagonal().sum(),matched_n=len(block),
        unranked=n-len(block),candidates_min=min(counts,default=0),
        candidates_max=max(counts,default=0),top1=(rr==1).sum(),top5=(rr<=5).sum(),
        mean_rank=rr.mean() if block else np.nan,
        median_rank=np.median(rr) if block else np.nan,
        median_matched=np.median([r['matched'] for r in block]) if block else np.nan))


if __name__ == '__main__':
    main()

