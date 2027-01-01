"""Run python cycles.py beside full.json and interior.json."""
import csv
import json
from itertools import product
from pathlib import Path

columns = ['sample','matrix','75+83','76+82','77+81','78+80','positive','current','physical','rank','at_least','n']
with open('cycles.csv','w',encoding='ascii',newline='') as out:
    writer=csv.writer(out)
    writer.writerow(columns)
    for sample in ['full','interior']:
        data=json.loads(Path(sample+'.json').read_text(encoding='utf-8-sig'))
        for label,matrices in data['matrices'].items():
            m=matrices['both']
            pairs=[(i,8-i) for i in range(4)]
            scores=[((m[i][i]+m[j][j])/2,(m[i][j]+m[j][i])/2) for i,j in pairs]
            delta=[a-b for a,b in scores]
            totals=[sum(s)/4 for s in product(*scores)]
            current,physical=totals[0],totals[-1]
            ref=data['tests']['no_center'][label]['both']['all']
            assert abs(current-ref['observed'])<1e-12 and abs(physical-ref['physical'])<1e-12
            writer.writerow([sample,label,*delta,sum(x>1e-12 for x in delta),current,physical,
                             1+sum(x>current+1e-12 for x in totals),
                             sum(x>=current-1e-12 for x in totals),len(totals)])
