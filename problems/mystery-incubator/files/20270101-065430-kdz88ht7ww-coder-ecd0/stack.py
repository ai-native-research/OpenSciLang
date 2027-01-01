"""Run python -B stack.py with test.py beside this file or in ../bundle522.

Campaign codes are anchor first, green source second (Y Yale, D Davies).
Scores are negative Pearson correlations. Higher indicates more green
aligned with darker non-green anchor cells. Only own reverse is flipped
left to right. 'both' averages the two sides per leaf before counting wins.
Each comparison uses finite pairs and counts strict wins separately from ties.
"""
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parent
if not (ROOT / 'test.py').is_file():
    sys.path.insert(0, str(ROOT.parent / 'bundle522'))
from test import maps, corr, mean, save

LEAVES = [i for i in range(2, 32) if i not in (11, 12, 13)]
FIELDS = ('under', 'opposite', 'own_reverse')
PAIRS = (('under', 'opposite'), ('own_reverse', 'under'),
         ('own_reverse', 'opposite'))


def load_images():
    sources = {'Y': ('combined521', '', '.jpg'), 'D': ('tiles522', 'f', '.png')}
    needed = sorted({i+d for i in LEAVES for d in (-1, 0, 1)})
    return {(campaign, i, side): maps(ROOT.parent / folder / f'{prefix}{i}{side}{ext}')
            for campaign, (folder, prefix, ext) in sources.items()
            for i in needed for side in 'rv'}


def compare(images, campaign, i, side, k):
    anchor, source = campaign
    step, reverse = (1, 'v') if side == 'r' else (-1, 'r')
    target = images[anchor, i, side][k]
    return dict(under_leaf=i+step, opposite_leaf=i-step,
                under=corr(images[source, i+step, side][0], target),
                opposite=corr(images[source, i-step, side][0], target),
                own_reverse=corr(images[source, i, reverse][0, :, ::-1], target))


def summarize(key, rows):
    result = dict(**key, leaves=len(rows))
    for field in FIELDS:
        values = np.array([row[field] for row in rows])
        result[field+'_n'] = np.isfinite(values).sum()
        result[field+'_mean'] = mean(values)
    for a, b in PAIRS:
        name = a+'_vs_'+b
        delta = np.array([row[name+'_delta'] for row in rows])
        delta = delta[np.isfinite(delta)]
        result[name+'_n'] = len(delta)
        result[name+'_mean_delta'] = mean(delta)
        result[name+'_wins'] = (delta > 0).sum()
        result[name+'_ties'] = (delta == 0).sum()
        result[name+'_losses'] = (delta < 0).sum()
    return result


def main():
    images = load_images()
    detail, summary = [], []
    for campaign in ('YY', 'DD', 'YD', 'DY'):
        for k, threshold in enumerate((130, 180), 1):
            groups = {side: [] for side in ('r', 'v', 'both')}
            for i in LEAVES:
                scores = {s: compare(images, campaign, i, s, k) for s in 'rv'}
                scores['both'] = dict(under_leaf='', opposite_leaf='',
                    **{f: (scores['r'][f]+scores['v'][f])/2 for f in FIELDS})
                for side, values in scores.items():
                    row = dict(campaign=campaign, threshold=threshold, side=side,
                               leaf=i, **values)
                    for a, b in PAIRS:
                        row[a+'_vs_'+b+'_delta'] = row[a]-row[b]
                    groups[side].append(row)
            for side, rows in groups.items():
                key = dict(campaign=campaign, threshold=threshold, side=side)
                detail.extend(rows)
                summary.append(summarize(key, rows))
    save(ROOT, 'per_leaf.csv', detail)
    save(ROOT, 'summary.csv', summary)
    print(len(detail), 'leaf rows,', len(summary), 'summary rows')


if __name__ == '__main__':
    main()
