import csv, sys, math, mpmath
rows=list(csv.DictReader(open(sys.argv[1])))
f=lambda r,k: float(r[k])
print("upper constants:")
seen=set()
for r in rows:
    key=(r['model'],r['gamma'])
    if key not in seen: seen.add(key); print(" ",key, r['upper_const'])
for lim,lab in [(0.01,"x<=0.01"),]:
    rs=[f(r,'eps')/f(r,'asym') for r in rows if f(r,'x')<=lim]
    print(lab,"eps/asym range %.4f %.4f n=%d"%(min(rs),max(rs),len(rs)))
rs=[f(r,'eps')/f(r,'asym') for r in rows if f(r,'x')==0.1]
print("x=0.1 eps/asym range %.4f %.4f"%(min(rs),max(rs)))
for r in rows:
    if r['model']=='thermal' and r['gamma']=='-1' and r['x'] in ('0.01','0.1','0.3'):
        print("thermal g=-1 x=%s upper/lower=%.3f"%(r['x'],f(r,'upper')/f(r,'lower')))
bad=[r for r in rows if not (f(r,'lower')<=f(r,'eps')*(1+1e-9) and f(r,'eps')<=f(r,'upper')*(1+1e-9))]
print("bound violations:",len(bad),"of",len(rows))
mpmath.mp.dps=30
c1=mpmath.mpf(1)/3-mpmath.sqrt(3)/(2*mpmath.pi)
c2=1-mpmath.sqrt(1-mpmath.mpf('0.09'))
for r in rows:
    if r['model']=='circ' and r['gamma']=='-2' and r['x']=='0.5': print("circ g=-2 x=.5: %.12f closed %s"%(f(r,'eps'),mpmath.nstr(c1,13)))
    if r['model']=='circ' and r['gamma']=='-1' and r['x']=='0.3': print("circ g=-1 x=.3: %.12f closed %s"%(f(r,'eps'),mpmath.nstr(c2,13)))
