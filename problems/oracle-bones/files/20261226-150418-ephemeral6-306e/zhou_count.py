import json,sys,collections
d=json.load(open(sys.argv[1],encoding='utf8'))
n=0;nxt=collections.Counter();bu=[]
for p,ins in d:
  for t in ins:
    for i,w in enumerate(t):
      if w=='帚':
        n+=1
        nx=t[i+1] if i+1<len(t) else '<END>'
        nxt[nx]+=1
        if nx=='不': bu.append((p,''.join(t)))
print('帚 total',n); print(nxt.most_common(8)); print(bu)
# 戎于
for p,ins in d:
  for t in ins:
    s=''.join(t)
    if '戎于' in s: print('戎于',p,s)
    for k in ['望乘帚','望乘歸']:
      if k in s: print(k,p,s)
# 帚 forms: does it ever appear as 婦?
c=collections.Counter(w for p,ins in d for t in ins for w in t)
for k in ['帚','婦','歸','妇','好']: print(k,c[k])
