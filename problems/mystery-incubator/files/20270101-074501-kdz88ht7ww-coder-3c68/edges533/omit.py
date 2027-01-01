"""Leave out every opening touching one quire in turn, from contrasts.csv."""
import csv
from statistics import mean
with open('contrasts.csv',newline='') as f:
    rows=list(csv.DictReader(f))
with open('omit.csv','w',newline='') as f:
    writer=csv.writer(f)
    writer.writerow(['method','minN','omit','openings','faceEx','reverseEx','crossScanSelfEx'])
    for method in ('frame','margin'):
        for n in (1,100):
            for q in range(8):
                subset=[r for r in rows if r['method']==method and int(r['n'])>=n and str(q) not in (r['srcQ'],r['dstQ'])]
                ids=set(r['opening'] for r in subset)
                def avg(k):
                    return format(mean(mean(float(r[k]) for r in subset if r['opening']==i and
                            (k!='selfEx' or r['pair'] in ('YD','DY'))) for i in ids),'.6f')
                writer.writerow([method,n,q,len(ids),avg('faceEx'),avg('reverseEx'),avg('selfEx')])
