import csv,statistics as st
from pathlib import Path
def read(folder):
 with open(folder+'/scores.csv') as f:
  return {(int(i),side,p,int(d),m):tuple(map(float,v)) for i,side,p,d,m,*v in list(csv.reader(f))[1:]}
a,b,c=map(read,['primary529','replica529','early529'])
assert len(a)==640 and a.keys()==b.keys() and len(c)==736
e=max(abs(x-y) for k in a for x,y in zip(a[k],b[k]))
assert e<1e-12
print('max error',e)
for m in ['green','dark']:
 for p in ['YY','DY','YD','DD']:
  for data in [c,a]:
   ids=sorted(set(k[0] for k in data))
   def avg(i,d,j):
    return st.mean(data[i,s,p,d,m][j] for s in 'rv')
   delta={i:avg(i,1,3)-avg(i,2,3) for i in ids}
   loo=[st.mean(v for i,v in delta.items() if (i-1)//8!=q) for q in set((i-1)//8 for i in ids)]
   print(m,p,len(ids),*(round(x,4) for x in [st.mean(avg(i,1,0)-avg(i,2,0) for i in ids),st.mean(avg(i,1,3) for i in ids),st.mean(delta.values()),min(loo)]),sum(v>0 for v in delta.values()))
