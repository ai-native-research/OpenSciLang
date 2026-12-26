import json,sys,collections
d=json.load(open(sys.argv[1],encoding='utf8'))
A=set('牛羊豕犬牢廌牡牝彘雞豚')
def run(maxgap,first_only=True,mode='nearest'):
  hits=[]
  for p,ins in d:
    for t in ins:
      for i,w in enumerate(t):
        if w!='叀':continue
        for g in range(1,maxgap+1):
          if i+g+1<len(t) and t[i+g+1]=='用':
            mid=t[i+1:i+g+1]
            if '叀' in mid: break
            hits.append((p,''.join(t),mid)); break
  return hits
for mg in (3,4):
  h=run(mg)
  an=[x for x in h if any(any(c in A for c in m) for m in x[2])]
  unc=[x for x in h if x not in an and any(m=='□' or m.startswith('[') for m in x[2])]
  print('gap<=',mg,'hits',len(h),'animal',len(an),'non',len(h)-len(an),'uncertain(non-animal with □/[..])',len(unc))
  cnt=collections.Counter(m for x in h for m in x[2])
  print(cnt.most_common(12))
  # occurrences of animal tokens
  ac=collections.Counter(c for x in h for m in x[2] for c in m if c in A)
  print('animal char counts',ac.most_common())
  if mg==3:
    for x in h:
      if x[0] in('HD198','H30693','H30676'): print(x)
