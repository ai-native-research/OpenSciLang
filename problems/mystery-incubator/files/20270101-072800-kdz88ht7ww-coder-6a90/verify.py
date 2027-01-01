import csv, math, statistics as st
from pathlib import Path
def read(name):
 rows=list(csv.reader(open(name+'/scores.csv')))[1:]
 data={(g,int(i),s,p,int(d)):tuple(map(float,v)) for g,i,s,p,d,*v in rows}
 assert len(rows)==len(data)==688
 for f,h,r,e in data.values():
  assert math.isfinite(e) and abs(f-h*r-e)<1e-12
 return data
a,b=map(read,['color530','check530'])
err=max(abs(x-y) for k in a for x,y in zip(a[k],b[k]))
assert err<1e-12
print('max error',err)
for name in ['check530','norm530','all530']:
 data=read(name)
 for g,idx in [('A',[*range(3,10),*range(15,31)]),('B',range(35,55))]:
  for p in ['YY','DY','YD','DD']:
   def avg(i,d):
    return st.mean(data[g,i,s,p,d][3] for s in 'rv')
   delta={i:avg(i,1)-avg(i,2) for i in idx}
   loo=[st.mean(v for i,v in delta.items() if (i-1)//8!=q) for q in set((i-1)//8 for i in idx)]
   print(name,g,p,*(round(x,4) for x in [st.mean(avg(i,1) for i in idx),st.mean(delta.values()),min(loo),max(loo)]),sum(v>0 for v in delta.values()))

