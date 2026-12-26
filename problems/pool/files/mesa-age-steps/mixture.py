#!/usr/bin/env python3
"""Exhaustive predecessor test with a common unknown start/end wind mixture.
Original work by dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/
Python 3.9+ with free_eta.py and the unmodified IOP Table 1 file.
Interval screens, signed-path cancellation and positive certificates use
outward rational bounds. Only displayed values are floats.
"""
import argparse
from fractions import Fraction as F
from pathlib import Path

from functools import lru_cache

from free_eta import (DIGEST, TARGET, G, LS, MS, RS, SIG, PI, MICRO,
                      bounds, check, down, pow10, read, root, up)


def intersect(window, lower, upper):
    # Enforce lower(lambda) <= upper(lambda) on a closed interval.
    # Each affine function is represented by its values at 0 and 1.
    g = lower[0]-upper[0]
    h = lower[1]-upper[1]
    if max(g,h) <= 0:
        return window
    if min(g,h) > 0:
        return None
    a,b = window
    root = g/(g-h)
    if g > 0:
        a = max(a,root)
    else:
        b = min(b,root)
    return None if a>b else (a,b)


def test(data,e):
    targets = TARGET+(632,)
    start = bounds(data,e,"start",targets)
    end = bounds(data,e,"end",targets)
    # s=1/eta is between affine upper and lower bounds on each edge.
    # The projection to lambda is the intersection of all pair inequalities.
    live = [((),(F(0),F(1)),[],[])]
    by_end={}
    for j in targets:
        choices = []
        check(len(start[j]) == len(end[j]), "endpoint domains")
        for (i,a,b),(k,c,d) in zip(start[j],end[j]):
            check(i == k and min(a,c)>0 and (b is None)==(d is None), "edge bounds")
            low = (1/b,1/d) if b is not None else (F(0),F(0))
            high = (1/a,1/c)
            check(low[0]<=high[0] and low[1]<=high[1], "self inequalities")
            choices.append((i,low,high))
        new = []
        for ps,window,lower,upper in live:
            for i,low,high in choices:
                w = window
                for l,h in zip(lower,upper):
                    w = intersect(w,low,h)
                    if w is None:
                        break
                    w = intersect(w,l,high)
                    if w is None:
                        break
                if w is not None:
                    new.append((ps+(i,),w,lower+[low],upper+[high]))
        live = new
        print("e",e,"through",j,"vectors",len(live))
        if j>=630:
            by_end[j]=[item[0] for item in live]
        if j>=630 and len(live)<=6:
            for ps,(a,b),_,_ in live:
                print("  parents",ps,"lambda outer",f"{float(a):.12f}",f"{float(b):.12f}")
        if j==631:
            check(len(live)==(1 if e==F(1,2) else 6),"seven-target control")
    check(len(live)==1 and live[0][0]==(624,624,626,627,628,629,630,631),
          "eight-target vector")
    a,b=live[0][1]
    check(a==0 and b<F("0.02"),"mixture constraint")
    certify(data,e,by_end)


# Local certificates, not a claim about wind settings in a stellar code.
# First remove common internal masses by taking signed sums over paths.
def common(data, ps, e, gravity):
    delta=e*MICRO
    @lru_cache(None)
    def wind(i,high):
        _,_,m,l,g,tau=data[i]
        h=delta if high else -delta
        if gravity:
            return from_g(m-h,l+h,g-h,high)
        return (F("4e-13")*root(LS/(4*PI*SIG*RS**2),high)*
                pow10(7+F(3,2)*l-2*tau+F(7,2)*h,high)/((m-h)*10**7))

    graph={}
    for j,i in enumerate(ps,625):
        check(data[i][2]-data[j][2]>2*delta and
              data[j][0]-data[i][0]>e*(data[i][1]+data[j][1]), "ordered edge")
        graph.setdefault(i,[]).append((j,(i,j,1)))
        graph.setdefault(j,[]).append((i,(i,j,-1)))

    def paths(k,prev,seq):
        if seq:
            yield k,seq
        for nxt,edge in graph[k]:
            if nxt!=prev:
                yield from paths(nxt,k,seq+[edge])

    def exposure(seq,end,high):
        # All edge durations are positive. Reverse the chosen extreme of
        # a rate on a traversed-backwards edge. Combine time coefficients.
        coeff={}
        for i,j,sign in seq:
            q=sign*wind(j if end else i,high if sign>0 else not high)
            coeff[i]=coeff.get(i,0)-q
            coeff[j]=coeff.get(j,0)+q
        return sum(x*data[k][0]+(1 if high else -1)*abs(x)*data[k][1]*e
                   for k,x in coeff.items())

    bounds_on_s=[]
    for i in graph:
        for j,seq in paths(i,None,[]):
            diff=data[i][2]-data[j][2]
            if diff<=0:
                continue
            check(diff>2*delta,"path mass order")
            # s*(m_i-m_j) is positive for a feasible mixture even when
            # the signed exposure at one pure endpoint would be negative.
            low=tuple(down(exposure(seq,v,False)/(diff+2*delta)) for v in (0,1))
            high=tuple(up(exposure(seq,v,True)/(diff-2*delta)) for v in (0,1))
            bounds_on_s.append((i,j,low,high))
    window=F(0),F(1)
    for i,j,l,_ in bounds_on_s:
        for k,r,_,h in bounds_on_s:
            window=intersect(window,l,h)
            if window is None:
                return None
    return window


def from_g(m,l,g,high):
    return (F("4e-13")*root(G*MS/m,high)*
            pow10(2+l-g/2,high)/(100*RS))


# Explicit root offsets, in last mass digits. Chosen by trial; not fitted
# by the verifier. Repeated parent rows refer to ONE physical state.
BASE=(624,624,626,627,628,629,630)
SHORT=(628,596,598,606,580,622)
CERTS=[
    (BASE+(631,),".0016","8.69866",{624:"-.4529"}),
    (SHORT,".6181874","8.0211907",
     {596:".2138",598:".1000",606:".2309",580:"-.2419",622:"-.2393"}),
    ((628,589,594,605,581,622,628),".615622","8.025947",
     {589:".6422",594:".1929",605:"-.9026",581:".9063",622:"-.1069"}),
    ((628,593,594,605,581,622,628),".615622","8.025947",
     {593:"-.8381",594:".1929",605:"-.9026",581:".9063",622:"-.1069"}),
    (SHORT+(628,),".618286","8.020775",
     {596:".0271",598:"-.0771",606:".1752",580:"-.2764",622:"-.5464"}),
    ((628,600,601,607,579,622,628),".6204382","8.0180888",
     {600:"-.9694",601:".2657",607:".7817",579:".9698",622:".9693"})
]


def witness(data,case,e):
    ps,x,y,roots=case
    lam,eta=F(x),F(y)
    delta=e*MICRO
    edges=dict(enumerate(ps,625))
    check(set(roots)==set(ps)-set(edges),"root states")
    shifts={600:99,626:99,579:-99,629:-99,622:-99,630:-99} if 600 in roots else {}
    def row(i):
        t,u,m,l,g,tau=data[i]
        b=F(shifts.get(i,0),100)
        check(abs(b)<e,"log or time displacement")
        return t+(-1 if i in roots else 1)*b*u,m,l+b*MICRO,g-b*MICRO,tau
    @lru_cache(None)
    def interval(j):
        t,m,l,g,_=row(j)
        if j in roots:
            v=m+F(roots[j])*MICRO
            return (v,v)
        i=edges[j]
        ti,_,li,gi,_=row(i)
        a,b=interval(i)
        scale=eta*(t-ti)
        check(scale>0,"nonpositive step")
        wmin=from_g(b,li,gi,False)
        wmax=from_g(a,li,gi,True)
        # For any parent value in [a,b], map the entire child mass box
        # strictly into itself. Continuity gives a fixed point. Further
        # images enclose it and supply one input box to all child edges.
        left,right=m-delta,m+delta
        for n in range(7):
            lo=down(a-scale*((1-lam)*wmax+lam*from_g(left,l,g,True)))
            hi=up(b-scale*((1-lam)*wmin+lam*from_g(right,l,g,False)))
            check(left<=lo<=hi<=right and (n or (lo>left and hi<right)),
                  ("fixed point",i,j,n))
            left,right=lo,hi
        return left,right

    maxoff=F(0)
    for j in sorted(set(edges)|set(roots)):
        a,b=interval(j)
        _,m,l,g,tau=row(j)
        maxoff=max(maxoff,abs(a-m)/MICRO,abs(b-m)/MICRO)
        check(m-delta<a<=b<m+delta,"mass displacement")
        # tau is determined from the same radius and mass. Invert
        # the surface identity to test its box without taking logs.
        factor=LS/(4*PI*SIG*G*MS*10**11)
        lower=factor*pow10(11+l+g-4*(tau+delta),True)
        upper=factor*pow10(11+l+g-4*(tau-delta),False)
        check(lower<a<=b<upper,("temperature displacement",j))
    print("certified e",e,"parents",ps,"lambda",x,"eta",y,
          "max mass offset [last digit, approx.]",f"{float(maxoff):.8f}")


def certify(data,e,by_end):
    # Through 631: exact counts after checking shared states. Through
    # 632: both tolerances admit the half-unit witness. No constraints
    # are imposed here on parents of roots or on the timestep controller.
    accepted={BASE}
    if e==1:
        accepted.update(case[0] for case in CERTS[2:])
    for gravity in (False,True):
        retained={}
        for ps in by_end[631]:
            w=common(data,ps,e,gravity)
            if w is not None:
                retained[ps]=w
        check(set(retained)==accepted,"signed-path survivors")
        lo,hi=retained[BASE]
        limit=(".001974",".004285") if gravity else (".002044",".004445")
        check(lo==0 and F(".0016")<=hi<F(limit[int(e==1)]),"upper bound")
        print("shared paths through 631 e",e,"using","g" if gravity else "Teff",
              "vectors",len(retained),"standard branch lambda upper",f"{float(hi):.12f}")
    check(by_end[632]==[BASE+(631,)],"extension")
    check(set(by_end[631])-accepted==({(628,602,603,586,572,622,628)} if e==1 else set()),
          "shared-state negative control")
    if e==F(1,2):
        check(set(by_end[630])=={BASE[:-1],SHORT},"shorter control")
        for case in CERTS[:2]:
            witness(data,case,e)
    else:
        for case in CERTS[2:]:
            witness(data,case,e)
    print("proved joint counts (wind mixture only) through 631, 632:",len(accepted),1)


def main(table):
    data = read(table)
    print("dainuofei | OpenAI Codex (GPT-6) | CC BY 4.0")
    print("Table 1 SHA-256", DIGEST)
    for e in (F(1,2),F(1)):
        test(data,e)


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("table",type=Path)
    main(cli.parse_args().table)
