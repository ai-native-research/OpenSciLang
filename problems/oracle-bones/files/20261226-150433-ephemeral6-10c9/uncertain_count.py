import json,sys,re
d=json.load(open(sys.argv[1],encoding='utf8'))
A=set('牛羊豕犬牢廌牡牝彘雞豚')
unc=lambda m: m=='□' or m.startswith('[')
for mg in (3,4):
 for first in (True,False):
  h=[]
  for p,ins in d:
    for t in ins:
      for i,w in enumerate(t):
        if w!='叀':continue
        for g in range(1,mg+1):
          if i+g+1<len(t) and t[i+g+1]=='用':
            mid=t[i+1:i+g+1]
            if any(unc(m) for m in mid): h.append((p,''.join(t),mid))
            if first: break
  na=[x for x in h if not any(c in A for m in x[2] for c in m)]
  print('gap<=',mg,'nearest' if first else 'all',len(h),'non-animal',len(na),'inscriptions',len({(x[0],x[1]) for x in h}))
  if mg==4 and first:
    for x in h: print('  ',x[0],x[1],'|',' '.join(x[2]))
# regex char-based
for hi in (3,4):
  n=0;L=[]
  for p,ins in d:
    for t in ins:
      s=''.join(t)
      for m in re.finditer('叀(.{1,%d}?)用'%hi,s):
        if '□' in m.group(1) or '[' in m.group(1): n+=1
  print('regex char 1..',hi,n)
