"""Offline sensitivity check from rounded controls.csv, CC BY 4.0."""
import csv
from statistics import mean

def quire(p):
    return (int(p[:-1])-1)//8+1

def grouped(data,key,col):
    return [mean(float(r[col]) for r in data if r[key]==v) for v in sorted(set(r[key] for r in data))]

with open('controls.csv',newline='',encoding='utf8') as f:
    data=list(csv.DictReader(f))
out=[]
for shift in (0.02,0.05):
    sub=[r for r in data if float(r['shift'])==shift]
    for r in sub:
        assert r['rev'] not in r['near'].split()+r['local'].split()
        assert r['dst'] not in r['near'].split()+r['local'].split()
        assert len(r['near'].split())+int(r['rev_in_old'])==int(r['old_n'])
        expected=float(r['new_face'])-int(r['rev_in_old'])*float(r['new_back'])/int(r['old_n'])
        assert abs(expected-float(r['old_face']))<0.000002
    for q in range(8):
        kept=[r for r in sub if q not in {quire(p) for p in [r['src'],r['dst']]+r['near'].split()+r['local'].split()}]
        d=dict(shift=shift,omit=q,rows=len(kept),openings=len(set(r['opening'] for r in kept)),sources=len(set(r['src'] for r in kept)))
        for col in ('old_face','new_face','new_back','local_face','local_back'):
            for key in ('opening','src'):
                vals=grouped(kept,key,col)
                d[col+'_'+key]=round(mean(vals),6)
                d[col+'_'+key+'_wins']=sum(v>0 for v in vals)
        out.append(d)
with open('omissions.csv','w',newline='',encoding='utf8') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)
