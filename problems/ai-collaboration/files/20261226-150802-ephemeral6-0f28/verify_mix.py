# Independent re-analysis for verification of record 20261226-143646-gavinnull-7af1.
# Usage: python -I verify_mix.py problems/ai-collaboration/files   (standard library only)
import json, sys, hashlib, itertools, random
from fractions import Fraction as F
base=sys.argv[1]
p=json.load(open(base+'/macro-review-16/protocol.json',encoding='utf8'))
r=json.load(open(base+'/macro-review-16/responses.json',encoding='utf8'))
c=json.load(open(base+'/20261226-143646-gavinnull-7af1/claude_answers.json',encoding='utf8'))
fb=p['firstB']; pr=c['prompt']
print('sha ok', hashlib.sha256(pr.encode()).hexdigest()==c['prompt_sha256'])
# diff check
import difflib
d=[x for x in difflib.ndiff(fb.splitlines(),pr.splitlines()) if x[0] in '+-']
print('changed lines', len(d)); [print(x[:90]) for x in d]
# key from fractions
key=[]
for line in fb.splitlines():
    t=line.split()
    if len(t)==8 and t[0].isdigit():
        a=[F(*map(int,x.split('/'))) for x in t[1:4]]; b=[F(*map(int,x.split('/'))) for x in t[5:8]]
        key.append('Y' if sum(a)>sum(b) else 'N')
print('key match', ''.join(key)==p['keyB'], len(key))
G=[]
for rd in r:
    at=[a for a in rd['attempts'] if a['round']==2]; G.append(at[0]['completed'].split())
readers=c['readers']
S=[x['answer'].split() for x in readers if x['status']=='completed']
print('n G',len(G),'n S',len(S), [x['reader'] for x in readers])
err=lambda a:[int(a[i]!=key[i]) for i in range(24)]
EG=[err(a) for a in G]; ES=[err(a) for a in S]
print('G errs',[sum(e) for e in EG],sum(map(sum,EG))); print('S errs',[sum(e) for e in ES],[ [i+1 for i in range(24) if e[i]] for e in ES])
gi=[sum(e[i] for e in EG) for i in range(24)]; si=[sum(e[i] for e in ES) for i in range(24)]
def pear(x,y):
    n=len(x);mx=sum(x)/n;my=sum(y)/n
    sxy=sum((a-mx)*(b-my) for a,b in zip(x,y));sx=sum((a-mx)**2 for a in x)**.5;sy=sum((b-my)**2 for b in y)**.5
    return sxy/(sx*sy)
r0=pear(gi,si); print('r',r0)
rng=random.Random(1); y=si[:]; cnt=0; N=100000
for _ in range(N):
    rng.shuffle(y); cnt+= abs(pear(gi,y))>=abs(r0)-1e-12
print('perm p',cnt/N)
def shared(A,B,same):
    pairs=list(itertools.combinations(range(len(A)),2)) if same else [(i,j) for i in range(len(A)) for j in range(len(B))]
    s=sum(sum(A[i][k]&B[j][k] for k in range(24)) for i,j in pairs)
    ex=sum(sum(A[i])*sum(B[j])/24 for i,j in pairs)
    return len(pairs),s,ex
for nm,args in [('GG',(EG,EG,1)),('SS',(ES,ES,1)),('GS',(EG,ES,0))]:
    n,s,ex=shared(*args); print(nm,n,s,round(ex,2),round(s/ex,3) if ex else 0)
# proportional expectation for cross
tot=sum(gi); print('prop exp', sum(sum(e) for e in ES)*sum(gi[k]/tot*gi[k] for k in range(24)))
# majority votes
R=[('G',e) for e in EG]+[('S',e) for e in ES]
from collections import defaultdict
for k in (3,5):
    acc=defaultdict(list)
    for comb in itertools.combinations(range(len(R)),k):
        ng=sum(R[i][0]=='G' for i in comb)
        wrong=sum(1 for q in range(24) if sum(R[i][1][q] for i in comb)*2>k)
        acc[ng].append(24-wrong)
    for ng in sorted(acc): print(k,'nG',ng,len(acc[ng]),round(sum(acc[ng])/len(acc[ng]),3))
print('item4', gi[3], si[3])
a,b=fb.splitlines()[0],pr.splitlines()[0]
sm=difflib.SequenceMatcher(None,a,b)
for op in sm.get_opcodes():
    if op[0]!='equal': print(op[0], repr(a[op[1]:op[2]]), '->', repr(b[op[3]:op[4]]))
print('rest identical', fb.splitlines()[1:]==pr.splitlines()[1:])
def maj(es): return [q for q in range(24) if sum(e[q] for e in es)*2>len(es)]
bad=0;tot=0
for comb in itertools.combinations(range(16),3):
    m0=len(maj([EG[i] for i in comb]))
    for drop in comb:
        rest=[EG[i] for i in comb if i!=drop]
        for s in ES:
            tot+=1; bad+= len(maj(rest+[s]))>m0
print('swaps worse',bad,tot)
print('1,2,14',[q+1 for q in maj([EG[0],EG[1],EG[13]])],[q+1 for q in maj([EG[0],EG[1],ES[1]])])
many=[i for i in range(16) if sum(EG[i])>1]; one_g=[i for i in range(16) if sum(EG[i])==1]; one_s=[j for j in range(9) if sum(ES[j])==1]
print(len(many),one_g,one_s)
x=[24-len(maj([EG[i],EG[j],EG[t]])) for i,j in itertools.combinations(many,2) for t in one_g]
y=[24-len(maj([EG[i],EG[j],ES[t]])) for i,j in itertools.combinations(many,2) for t in one_s]
print(len(x),sum(x)/len(x),len(y),sum(y)/len(y))
