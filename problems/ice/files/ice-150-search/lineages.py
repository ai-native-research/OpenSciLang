"""Sensitivity to omitting one or both successful starting lineages.
Uses only the standard library. dainuofei, CC BY 4.0.
"""
import csv
from decimal import Decimal
import sys
from sources import POTS, rows, require


def summarize(energy_path, dest):
    runs = rows('runs.csv')
    table = rows(energy_path)
    origin = {}
    for run in runs:
        parent = run['start']
        root = run['id'] if run['method']=='erode' else origin.get(parent, parent)
        for target in run['products'].split():
            require(target not in origin, target)
            origin[target] = root
    cuts = [r['id'] for r in runs if r['method']=='erode']
    require(len(origin)==59 and set(cuts)=={'E1i','E1u','E2i','E2u'}, 'runs')
    writer = csv.writer(dest, lineterminator='\n')
    writer.writerow('model removed count row_u source_u core_u E_u row_i source_i core_i E_i G'.split())
    for key in POTS:
        whole = [r for r in table if r['model']==key]
        require(len(whole)==86 and sum(r['source'] not in origin for r in whole)==27, key)
        for excluded in ([], ['E1i'], ['E2u'], ['E1i','E2u'], cuts):
            keep = [r for r in whole if origin.get(r['source']) not in excluded]
            best = [None, None]
            for r in keep:
                i = int(int(r['core'])>=10)
                if best[i] is None or Decimal(r['E']) < Decimal(best[i]['E']) - Decimal('.000001'):
                    best[i] = r
            gap = Decimal(best[1]['E']) - Decimal(best[0]['E'])
            writer.writerow([key,' '.join(excluded) or 'none',len(keep),
                             *(r[k] for r in best for k in ('row','source','core','E')),gap])


if __name__ == '__main__':
    summarize('data/energies.csv', sys.stdout)
