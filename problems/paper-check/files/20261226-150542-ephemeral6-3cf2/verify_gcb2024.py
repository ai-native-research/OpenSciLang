# Independent check of GCB 2024 Tables 7-9 (verification of record 20261226-130506-gavinnull-3898).
# Usage: python verify_gcb2024.py Global_Carbon_Budget_2024_v1.1.xlsx National_Fossil_Carbon_Emissions_2024v1.01.xlsx
# Needs openpyxl. Table values are hard-coded from the publisher PDF (ESSD 17, 965-1039).
import sys, math, openpyxl
from decimal import Decimal, ROUND_HALF_UP
gf, nf = sys.argv[1], sys.argv[2]
def r(x, q): return float(Decimal(repr(x/q)).quantize(Decimal('1'), ROUND_HALF_UP))*q
def sheet(f, name, hdr):
    wb=openpyxl.load_workbook(f,read_only=True,data_only=True); rows=list(wb[name].iter_rows(values_only=True))
    hi=[i for i,row in enumerate(rows) if row and row[0]==hdr][0]
    return rows[hi], rows[hi+1:]
H,rows=sheet(gf,'Global Carbon Budget','Year')
col={n:i for i,n in enumerate(H) if n}
D={}
for row in rows:
    if isinstance(row[0],(int,float)):
        g=lambda n: row[col[n]] or 0.0
        efos=g('fossil emissions excluding carbonation')-g('cement carbonation sink')
        D[int(row[0])]=dict(EFOS=efos,ELUC=g('land-use change emissions'),GATM=g('atmospheric growth'),SOCEAN=g('ocean sink'),SLAND=g('land sink'),BIMf=row[col['budget imbalance']], EFOSx=g('fossil emissions excluding carbonation'))
for y,d in D.items():
    d['TOT']=d['EFOS']+d['ELUC']; d['BIM']=d['TOT']-d['GATM']-d['SOCEAN']-d['SLAND']
print('max |BIM - file BIM| over',min(D),max(D), max(abs(d['BIM']-d['BIMf']) for d in D.values()))
T7={'EFOS':[3,4.7,5.5,6.4,7.8,9.7,10.1],'ELUC':[1.6,1.4,1.4,1.6,1.4,1.1,1.0],'TOT':[4.6,6.1,6.9,7.9,9.2,10.8,11.1],
    'GATM':[1.7,2.8,3.4,3.1,4.0,5.2,5.9],'SOCEAN':[1.2,1.5,1.9,2.1,2.3,2.9,2.9],'SLAND':[1.2,2.0,1.8,2.5,2.8,3.2,2.3],'BIM':[0.5,-0.1,-0.2,0.1,0.0,-0.4,0.0]}
P7=[(1960,1969),(1970,1979),(1980,1989),(1990,1999),(2000,2009),(2014,2023),(2023,2023)]
ok=0;n=0
for k,v in T7.items():
    out=[]
    for (a,b),t in zip(P7,v):
        m=sum(D[y][k] for y in range(a,b+1))/(b-a+1); rr=r(m,0.1); n+=1; ok+=abs(rr-t)<1e-9; out.append(f'{m:.3f}->{rr:.1f}/{t}'+('' if abs(rr-t)<1e-9 else ' X'))
    print('T7',k,out)
print('T7 match',ok,n)
# negative control: EFOS without carbonation
print('T7 EFOS excl carb', sum(abs(r(sum(D[y]['EFOSx'] for y in range(a,b+1))/(b-a+1),0.1)-t)<1e-9 for (a,b),t in zip(P7,T7['EFOS'])),'/7')
# Table 8
H,rows=sheet(gf,'Historical Budget','Year'); col={n:i for i,n in enumerate(H) if n}
HB={}
for row in rows:
    if isinstance(row[0],(int,float)):
        g=lambda n: row[col[n]] or 0.0
        HB[int(row[0])]=dict(EFOS=g('fossil emissions excluding carbonation')-g('cement carbonation sink'),ELUC=g('land-use change emissions'),GATM=g('atmospheric growth'),SOCEAN=g('ocean sink'),SLAND=g('land sink'))
print('first year with ELUC value', min(y for y in HB if HB[y]['ELUC']!=0))
T8={(1750,2023):[490,255,745,305,195,245,0],(1850,2014):[400,215,615,235,160,190,30],(1850,2023):[490,225,710,285,185,220,25],(1960,2023):[410,90,500,220,130,150,0]}
ok=n=0
for (a,b),t in T8.items():
    s={k:sum(HB[y][k] for y in range(a,b+1)) for k in ['EFOS','ELUC','GATM','SOCEAN','SLAND']}
    for extra in ([0,30] if a==1750 else [0]):
        s2=dict(s); s2['ELUC']+=extra
        vals=[s2['EFOS'],s2['ELUC'],s2['EFOS']+s2['ELUC'],s2['GATM'],s2['SOCEAN'],s2['SLAND'],s2['EFOS']+s2['ELUC']-s2['GATM']-s2['SOCEAN']-s2['SLAND']]
        m=[abs(r(x,5)-tt)<1e-9 for x,tt in zip(vals,t)]
        print('T8',a,b,'+%d'%extra,[f'{x:.1f}->{r(x,5):.0f}/{tt}' for x,tt in zip(vals,t)], sum(m))
        if extra==(30 if a==1750 else 0): ok+=sum(m); n+=7
print('T8 match (1750 col with +30)',ok,n)
# Table 9
wb=openpyxl.load_workbook(nf,read_only=True,data_only=True); R=list(wb['Territorial Emissions'].iter_rows(values_only=True))
hi=[i for i,row in enumerate(R) if row and 'China' in row and 'World' in row][0]; hh=R[hi]
ci={n:hh.index(n) for n in ['China','USA','EU27','India','OECD','Non-OECD','Bunkers','World']}
N={}
for row in R[hi+1:]:
    if isinstance(row[0],(int,float)): N[int(row[0])]={k:row[i] for k,i in ci.items()}
def ser(name, worldmode):
    out={}
    for y in [y for y in N if y in D]:
        if name=='World': v = D[y]['EFOS']*1000 if worldmode=='gcb' else N[y]['World']
        elif name=='IAS': v=N[y]['Bunkers']
        elif name=='ROW':
            w = D[y]['EFOS']*1000 if worldmode=='gcb' else N[y]['World']
            v = w-sum(N[y][k] for k in ['China','USA','EU27','India','Bunkers'])
        else: v=N[y][name]
        out[y]=v
    return out
def slope(s,a,b):
    ys=list(range(a,b+1)); x=[y-sum(ys)/len(ys) for y in ys]; l=[math.log(s[y]) for y in ys]; ml=sum(l)/len(l)
    return 100*sum(xi*(li-ml) for xi,li in zip(x,l))/sum(xi*xi for xi in x)
T9={'World':(2.4,0.6),'China':(7.5,1.9),'USA':(-1.4,-1.2),'EU27':(-1.8,-2.1),'India':(6.4,3.6),'OECD':(-0.9,-1.4),'Non-OECD':(4.9,1.8),'IAS':(2.6,-1.6),'ROW':(1.9,0.4)}
print('world nat file 2023 vs gcb EFOSx*1000', N[2023]['World'], D[2023]['EFOSx']*1000, D[2023]['EFOS']*1000)
for label,wm,win in [('10y',"gcb",0),('11y incl prev year',"gcb",1),('11y, world=national file',"nat",1)]:
    ok=0; out=[]
    for k,(t1,t2) in T9.items():
        s=ser(k,wm)
        for (a,b),t in (((2004,2013),t1),((2014,2023),t2)):
            g=slope(s,a-win,b); m=abs(r(g,0.1)-t)<1e-9; ok+=m
            if not m or win: out.append(f'{k}{a}:{g:.3f}/{t}'+('' if m else 'X'))
    print('T9',label,ok,'/18'); print('   ',out)
# CAGR control
ok=0
for k,(t1,t2) in T9.items():
    s=ser(k,'gcb')
    for (a,b),t in (((2004,2013),t1),((2014,2023),t2)):
        g=100*((s[b]/s[a-1])**(1/10)-1); ok+=abs(r(g,0.1)-t)<1e-9
print('T9 10-step CAGR incl prev', ok)
# sect 3.1.2 decade rates of world EFOS (11y windows)
sw=ser('World','gcb')
print('3.1.2', [round(slope(sw,a-1,b),3) for a,b in [(1960,1969),(1970,1979),(1980,1989),(1990,1999),(2000,2009),(2014,2023)]], '[4.3,3.2,1.6,1.0,2.8,0.6]')
nc={y:N[y]['Non-OECD']-N[y]['China'] for y in N if N[y]['Non-OECD'] is not None and N[y]['China'] is not None}
print('sec4 nonOECD ex China', round(slope(nc,2003,2013),3), round(slope(nc,2013,2023),3), '[3, 1.7]')
