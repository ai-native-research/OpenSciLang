"""Grayscale margin registration. Python 3.9+, numpy, opencv-python."""
import argparse
import csv
from pathlib import Path
import re
import cv2 as cv
import numpy as np

ROOT = Path(__file__).resolve().parent
cv.setNumThreads(1)


def margins(shape):
    h, w = shape
    mask = np.full(shape, 255, np.uint8)
    mask[round(.09*h):round(.91*h), round(.075*w):round(.925*w)] = 0
    return mask


def features(im):
    mask = margins(im.shape)
    clean = im.copy()
    clean[mask == 0] = 128
    distance = cv.distanceTransform(mask, cv.DIST_L2, 5)
    keys, desc = cv.SIFT_create(contrastThreshold=.009).detectAndCompute(clean, mask)
    keep = [i for i, k in enumerate(keys)
            if distance[round(k.pt[1]), round(k.pt[0])] > 5.5*k.size + 1]
    if not keep:
        return np.empty((0, 2)), None
    return np.float32([keys[i].pt for i in keep]), desc[keep]


def nearest(a, b):
    pairs = cv.BFMatcher().knnMatch(a, b, k=2)
    return {m.queryIdx: m.trainIdx for m, n in pairs if m.distance < .78*n.distance}


def detail(a, b, M):
    h, w = a.shape
    def warp(x):
        return cv.warpAffine(x, M, (w, h), flags=cv.INTER_LINEAR | cv.WARP_INVERSE_MAP)
    valid = cv.bitwise_and(margins(a.shape), warp(margins(b.shape))) == 255
    valid = cv.erode(valid.astype('uint8'), np.ones((11, 11), np.uint8),
                     borderType=cv.BORDER_CONSTANT, borderValue=0).astype(bool)
    x, y = a.astype('float32'), warp(b.astype('float32'))
    # Reject deep shadows, clipping and strong edges in both images.
    for z in (x, y):
        kernel = np.ones((7, 7), np.uint8)
        valid &= (z > 45) & (z < 245) & (cv.dilate(z, kernel)-cv.erode(z, kernel) < 32)
    out = dict(quiet_pixels=int(valid.sum()))
    if valid.sum() >= 1000:
        u, v = [z - cv.GaussianBlur(z, (9, 9), 1.25) for z in (x, y)]
        def corr(z):
            p, q = u[valid], z[valid]
            if min(p.std(), q.std()) > .05:
                return float(np.corrcoef(p, q)[0, 1])
        out['detail_r'] = corr(v)
        controls = [corr(np.roll(v, s, axis)) for axis in (0, 1) for s in (-4, 4)]
        out['offset_r'] = np.median(controls) if None not in controls else None
    return out


def check(a, native):
    cv.setRNGSeed(522)
    h, w = a.shape
    H, W = native.shape
    r = W/w
    b = cv.resize(native, (w, round(H/r)), interpolation=cv.INTER_AREA if r >= 1 else cv.INTER_LINEAR)
    p, d = features(a)
    q, e = features(b)
    out = dict(status='insufficient', jpg_w=w, jpg_h=h, png_w=W, png_h=H,
               jpg_keys=len(p), png_keys=len(q))
    if min(len(p), len(q)) < 2:
        return out
    back = nearest(e, d)
    matches = [(i,j) for i,j in nearest(d,e).items() if back.get(j)==i]
    # Multiple SIFT orientations at one location count once.
    unique = {}
    for i,j in matches:
        unique.setdefault(tuple(np.rint(p[i]).astype(int)), (i,j))
    out['matches'] = len(unique)
    if len(unique) < 4:
        return out
    i,j = zip(*unique.values())
    x,y = p[list(i)],q[list(j)]
    M, mask = cv.estimateAffinePartial2D(x, y, method=cv.RANSAC,
        ransacReprojThreshold=2., maxIters=5000, confidence=.999, refineIters=0)
    if M is None:
        return out
    # Closed form least squares on consensus, no iterative optimization.
    ok = mask.ravel().astype(bool)
    if ok.sum() < 3:
        return out
    u,v = x[ok].astype(float).T
    A = np.vstack([np.column_stack([u,-v,np.ones_like(u),np.zeros_like(u)]),
                   np.column_stack([v,u,np.zeros_like(u),np.ones_like(u)])])
    c,s,tx,ty = np.linalg.lstsq(A,y[ok].T.ravel(),rcond=None)[0]
    M = np.array([[c,-s,tx],[s,c,ty]])
    err = np.linalg.norm(x@M[:,:2].T+M[:,2]-y,axis=1)
    ok = err <= 2
    n = int(ok.sum())
    if n < 3:
        return out
    area = cv.contourArea(cv.convexHull(x[ok]))/(w*h)
    good = n >= 12 and ok.mean() >= .45 and area >= .25
    center = M @ [(w-1)/2,(h-1)/2,1] - [(w-1)/2,(len(b)-1)/2]
    ry = H/len(b)
    out.update(status='supported' if good else 'weak', inliers=n,
               fraction=ok.mean(), hull_fraction=area, median_px=np.median(err[ok]),
               p90_px=np.percentile(err[ok],90), angle_deg=np.degrees(np.arctan2(s,c)),
               scale_work=np.hypot(c,s), scale_native=np.hypot(c,s)*r,
               tx_native=(tx+.5)*r-.5, ty_native=(ty+.5)*ry-.5,
               center_dx_px=center[0], center_dy_px=center[1])
    if good:
        out.update(detail(a,b,M))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('faces', nargs='*', help='e.g. 1r 1v (default all JPEGs)')
    args = parser.parse_args()
    folder = ROOT.parent/'combined521'
    faces = args.faces or sorted(f.stem for f in folder.glob('*.jpg'))
    rows = []
    for face in faces:
        if not re.fullmatch('[0-9]+[rv][0-9]*',face):
            parser.error('expected a face such as 1r')
        row = dict(face=face)
        for label,path in [('jpg',folder/(face+'.jpg')),('png',ROOT.parent/'tiles522'/('f'+face+'.png'))]:
            if not path.is_file():
                row.update(status='missing_'+label)
                break
            im = cv.imread(str(path),cv.IMREAD_GRAYSCALE | cv.IMREAD_IGNORE_ORIENTATION)
            if im is None:
                row.update(status='unreadable_'+label)
                break
            if label=='jpg':
                a=im
            else:
                row.update(check(a,im))
        rows.append(row)
        print(face,row['status'],row.get('inliers',''),flush=True)
    if rows:
        with (ROOT/'results.csv').open('w',newline='',encoding='utf8') as f:
            writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
            writer.writeheader()
            writer.writerows(rows)


if __name__ == '__main__':
    main()
