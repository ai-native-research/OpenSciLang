"""python -B split.py beside mask.py/test.py or in a sibling of bundle522."""
import csv
import sys
from pathlib import Path
import numpy as np

here = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(here if (here/'mask.py').exists() else here.parent/'bundle522'))
from mask import extract, variants
from test import corr, MODES


def main():
    anchors = [i for i in range(2, 32) if i not in (11, 12, 13)]
    leaves = sorted({i+d for i in anchors for d in (-1, 0, 1)})
    ix = {leaf:k for k,leaf in enumerate(leaves)}
    data = extract(list(map(str, leaves)))
    rows = []
    for b,t,cells,light in variants(data):
        if cells != 'common4':
            continue
        for g in 'YD':
            green = data[g][:,:,0]
            # Both green sources have full support on every face.
            assert np.isfinite(green).all()
            for mode in ('horizontal','identity'):
                x = MODES['direct' if mode == 'identity' else mode](green)
                for i in anchors:
                    r = ix[i]
                    def pair(j):
                        v = ix[j]
                        rv = corr(x[r,0],light[v,1])
                        vr = corr(x[v,1],light[r,0])
                        return rv,vr,(rv+vr)/2
                    for direction,prev,nxt in zip(('rv','vr','both'),pair(i-1),pair(i+1)):
                        rows.append(dict(green=g,brightness=b,threshold=t,mode=mode,
                            direction=direction,recto=i,quire=(i-1)//8+1,
                            previous=prev,following=nxt,delta=prev-nxt))
    # Keep identical anchors for every comparison.
    bad = {a['recto'] for a in rows if not np.isfinite(a['delta'])}
    print('Excluded nonfinite anchors:', sorted(bad))
    summary = []
    groups = {}
    for a in rows:
        if a['recto'] in bad:
            continue
        for q in (['all',a['quire']] if a['mode']=='horizontal' else ['all']):
            key = tuple(a[k] for k in ('green','brightness','threshold','mode','direction'))+(q,)
            groups.setdefault(key,[]).append(a['delta'])
    for (g,b,t,m,d,q),values in sorted(groups.items(),key=lambda kv:str(kv[0])):
        z = np.array(values)
        summary.append(dict(green=g,brightness=b,threshold=t,mode=m,direction=d,
            quire=q,n=len(z),wins=int(sum(z>0)),ties=int(sum(z==0)),mean_delta=z.mean()))
    for name,records in [('split_pairs.csv',rows),('split_summary.csv',summary)]:
        with (here/name).open('w',newline='',encoding='utf-8') as f:
            writer = csv.DictWriter(f,fieldnames=records[0])
            writer.writeheader()
            writer.writerows(records)
    for a in summary:
        if a['quire']=='all' or a['direction']=='both':
            print('{green}{brightness} {threshold} {mode} {direction} {quire} {wins}/{n} {mean_delta:+.5f}'.format(**a))


if __name__ == '__main__':
    main()
