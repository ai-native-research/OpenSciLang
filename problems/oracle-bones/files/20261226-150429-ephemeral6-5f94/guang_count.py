import json,sys,collections
d=json.load(open(sys.argv[1],encoding='utf8'))
def rows(ch):
  out=[]
  for p,ins in d:
    for t in ins:
      if ch in t: out.append((p,''.join(t)))
  return out
for ch in ['光','羴']:
  r=rows(ch); print(ch,len(r),'pieces',len({p for p,_ in r}))
  for x in r: print('  ',x)
# who 獲羌: token before 獲 (skip 不/其/弗/亡 negatives)
c=collections.Counter(); ex=collections.defaultdict(list)
for p,ins in d:
  for t in ins:
    for i,w in enumerate(t):
      if w=='獲' and i+1<len(t) and t[i+1]=='羌':
        j=i-1
        while j>=0 and t[j] in ('不','其','弗','亡','允','勿','叀','隹'): j-=1
        s=t[j] if j>=0 else '<START>'
        c[s]+=1; ex[s].append(p)
print(c.most_common(12)); 
for k in ['戉','臿','光']: print(k,ex[k])
# these names after 翦/戎 (object) or before (subject)
for k in ['戉','臿','光','[7b9lf]']:
  for p,ins in d:
    for t in ins:
      for i,w in enumerate(t):
        if w in('翦','戎') :
          after=t[i+1:i+3]; before=t[max(0,i-3):i]
          if k in after or k in before: print(k,w,p,''.join(t))
