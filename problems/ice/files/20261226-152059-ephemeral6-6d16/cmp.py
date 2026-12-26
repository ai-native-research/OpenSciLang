import sys, glob
cols="E_relax ZPE F50 F100 F150 ZPE_D F150_D".split()
mine={}
for p in glob.glob("out-*.txt"):
    for l in open(p,encoding='utf-8'):
        w=l.split()
        if w[0]=="file": continue
        mine[w[0]]=dict(model=w[1],n=int(w[2]),E=float(w[4]),ZPE=float(w[10]),F50=float(w[11]),F100=float(w[12]),F150=float(w[13]),ZPED=float(w[14]),F150D=float(w[15]),numin=float(w[8]),nimag=int(w[6]))
theirs={}
for l in open(sys.argv[1],encoding='utf-8'):
    w=l.split()
    if w[0]=="file": continue
    theirs[w[0]]=dict(E=float(w[4]),ZPE=float(w[10]),F50=float(w[11]),F100=float(w[12]),F150=float(w[13]),ZPED=float(w[14]),F150D=float(w[15]))
md={k:0 for k in ["E","ZPE","F50","F100","F150","ZPED","F150D"]}
for f,t in theirs.items():
    if f not in mine: print("missing",f); continue
    for k in md: md[k]=max(md[k],abs(mine[f][k]-t[k]))
print("compared",len([f for f in theirs if f in mine]),"structures; max |mine-theirs| per column:",{k:round(v,4) for k,v in md.items()})
print("nimag total",sum(m['nimag'] for m in mine.values()),"lowest nu",min(m['numin'] for m in mine.values()))
best={}
for f,m in mine.items():
    rest=f[len(m["model"])+1:].split("-from-")[0].replace(".xyz",""); ice=rest.endswith("-ice")
    key=(m['model'],m['n'],ice)
    if key not in best or m['E']<best[key][1]['E']: best[key]=(f,m)
print("model n | dE | dE+dZPE | dF50 | dF100 | dF150 | dF150(D2O) | reduction@150 | files")
for model in ["tip4p","tip4p-2005","tip4p-ice"]:
    for n in sorted({k[1] for k in best if k[0]==model}):
        if (model,n,False) not in best or (model,n,True) not in best: continue
        (fa,a),(fb,b)=best[(model,n,False)],best[(model,n,True)]
        dE=b['E']-a['E']; d=lambda k:dE+b[k]-a[k]
        print(f"{model} {n} | {dE:+.1f} | {d('ZPE'):+.1f} | {d('F50'):+.1f} | {d('F100'):+.1f} | {d('F150'):+.1f} | {dE+b['F150D']-a['F150D']:+.1f} | {(dE-d('F150'))/abs(dE)*100:.1f}% | {fa}, {fb}")
# free-energy-selected for tip4p 90/150
for model in ["tip4p","tip4p-2005","tip4p-ice"]:
  for n in (90,150):
    s={}
    for f,m in mine.items():
        if m['model']!=model or m['n']!=n: continue
        ice=f[len(model)+1:].split("-from-")[0].replace(".xyz","").endswith("-ice"); G=m['E']+m['F150']
        if ice not in s or G<s[ice][1]: s[ice]=(f,G)
    if len(s)==2: print("F150-selected",model,n,f"{s[True][1]-s[False][1]:+.1f}",s[False][0],s[True][0])
