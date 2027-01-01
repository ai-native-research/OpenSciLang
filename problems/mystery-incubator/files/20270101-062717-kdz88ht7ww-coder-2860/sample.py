"""Usage: python sample.py ZL3b-n.txt"""
from itertools import permutations

import numpy as np
from collections import Counter, defaultdict
from hashlib import sha256
import csv
import random
import math
from pathlib import Path
import re
import sys

SHA = "bf5b6d4ac1e3a51b1847a9c388318d609020441ccd56984c901c32b09beccafc"
SCALE = 10**12
BLOCKS = {"HA1": "ABCDEFG", "BB2": "M", "SB3": "T"}

# read and select copied from ../replica/leaf_pairs.py for standalone use.
def read(path):
    data = Path(path).read_bytes()
    if sha256(data).hexdigest() != SHA:
        raise ValueError("Unexpected transcription SHA-256")
    meta, words = {}, defaultdict(list)
    for row in data.decode("utf-8").splitlines():
        header = re.match(r"<f(\d+)([rv])>", row)
        if header:
            meta[int(header[1]), header[2]] = dict(re.findall(r"\$([A-Z])=([^\s>]+)", row))
        line = re.match(r"<f(\d+)([rv])\.\d+,.P[^>]*>\s+(.*)", row)
        if line:
            clean = re.sub(r"<![^>]*>", "", line[3])
            clean = re.sub(r"\[([^\]]*)\]", lambda m: m[1].split(":")[0], clean)
            for field in re.split(r"<[^>]+>|[., ]+", clean):
                token = re.sub("[^a-z]", "", field)
                if token:
                    words[int(line[1]), line[2]].append(token)
    return meta, words


def select(meta, words, block, strict, drop_center):
    sheets, positions, groups, texts = defaultdict(list), defaultdict(list), {}, {}
    for (leaf, side), tag in meta.items():
        q = tag["Q"]
        if q not in BLOCKS[block] or side != "r":
            continue
        positions[q].append(leaf)
        eligible = []
        for face in "rv":
            info = meta[leaf, face]
            assert (q, tag["B"]) == (info["Q"], info["B"])
            tokens = words[leaf, face]
            if "".join(info.get(k, "") for k in "ILH") == block and len(tokens) >= 20:
                eligible.append(tokens)
        if len(eligible) >= (2 if strict else 1):
            texts[leaf] = sum(eligible, [])
            sheets[q, tag["B"]].append(leaf)
    for q, order in positions.items():
        pairs = sorted(tuple(ls) for (quire, b), ls in sheets.items()
                       if q == quire and len(ls) == 2 and
                       (not drop_center or order.index(ls[1]) > order.index(ls[0]) + 1))
        if len(pairs) >= 2:
            assert max(i for i, j in pairs) < min(j for i, j in pairs)
            groups[q] = pairs
    return groups, {leaf: texts[leaf] for g in groups.values() for p in g for leaf in p}


def vector(words):
    return Counter(pair for w in words for pair in zip("^" + w, w + "$"))


def middle20(tokens):
    return [tokens[(2*k+1)*len(tokens)//40] for k in range(20)]



# Selection, parsing, cosine and midpoints above follow bundle517/perm.py.
N = 2000
TOTAL = 10368
SEED = 519

def evaluate(pages, design):
    counts = {k: vector(v) for k,v in pages.items()}
    norms = {k: sum(x*x for x in c.values()) for k,c in counts.items()}
    def scores(a,b):
        dot = sum(x*counts[b].get(k,0) for k,x in counts[a].items())
        return np.array([round(SCALE*dot/math.sqrt(norms[a]*norms[b])),
                         round(SCALE*dot/(len(pages[a])*len(pages[b])))], dtype=np.int64)
    pool = np.zeros((1,2), dtype=np.int64)
    sections = []
    for groups in design.values():
        observed = np.zeros(2,dtype=np.int64)
        n = 0
        for pairs in groups.values():
            n += len(pairs)
            matrix = np.array([[scores((i,'r'),(j,'v')) + scores((i,'v'),(j,'r'))
                                - scores((i,'r'),(j,'r')) - scores((i,'v'),(j,'v'))
                                for _,j in pairs] for i,_ in pairs])
            idx = np.arange(len(pairs))
            perms = np.array(list(permutations(idx)))
            sums = matrix[idx,perms].sum(axis=1)
            observed += sums[0]
            pool = (pool[:,None,:]+sums).reshape(-1,2)
        sections.append(observed/(2*SCALE*n))
    assert pool.shape == (TOTAL,2)
    hits = (pool >= pool[0]).sum(axis=0)
    return [(int(h),h/TOTAL,d,*s) for h,d,s in
            zip(hits,pool[0]/(36*SCALE),zip(*sections))]

def run(path):
    meta, words = read(path)
    design = {b:select(meta,words,b,True,True)[0] for b in BLOCKS}
    assert [sum(map(len,g.values())) for g in design.values()] == [12,3,3]
    pages = {(i,s):words[i,s] for g in design.values() for pairs in g.values()
             for pair in pairs for i in pair for s in 'rv'}
    assert len(pages)==72
    rng = random.Random(SEED)
    full = evaluate(pages,design)
    mid = evaluate({k:middle20(v) for k,v in pages.items()},design)
    assert full[0][0]==11 and mid[0][0]==992
    trials = [evaluate({k:rng.sample(v,20) for k,v in pages.items()},design)
              for _ in range(N)]
    with open('draws.csv','w',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['draw','metric','hits','upper','D',*BLOCKS])
        for label,rows in [('full',full),('midpoint',mid),*enumerate(trials,1)]:
            for metric,row in zip(('cosine','dot'),rows):
                writer.writerow([label,metric,*row])
    for m in range(2):
        rows = np.array([t[m] for t in trials])
        ok = rows[:,1] <= .05
        print('full',full[m],'mid',mid[m])
        print('recover',ok.sum(),'positive',(rows[:,2:]>0).sum(0),'zero',(rows[:,2:]==0).sum(0))
        print('quantiles',np.quantile(rows[:,2],[.025,.05,.25,.5,.75,.95,.975]))
        print('<=mid D,tail',sum(rows[:,2]<=mid[m][2]),sum(rows[:,0]<=mid[m][0]))
        for signs in sorted(set(map(tuple,np.sign(rows[:,3:]).astype(int)))):
            mask = (np.sign(rows[:,3:])==signs).all(1)
            print(signs,mask.sum(),sum(ok & mask))

if __name__ == '__main__':
    run(sys.argv[1])


