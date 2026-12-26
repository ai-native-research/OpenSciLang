#!/usr/bin/env python3
"""Sensitivity to freeing just age 625. All candidate starts in the 1.5 track.
Original work by dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/
Python 3.9+, free_eta.py, original IOP Table 1. Time comparisons by fractions.
This counterfactual changes one input. It does not propose correcting that input.
"""
import argparse
from pathlib import Path
from fractions import Fraction as F

from free_eta import (DIGEST, MICRO, TARGET, PI, LS, SIG, RS, read, check,
                      bounds, screen, root, pow10)

A, C = 625, F(6,5)


def erased(data,e):
    delta = e*MICRO
    # Remove age-dependent constraints on edges involving A first.
    # A placeholder (0,+infinity) conveys no restriction on common eta.
    edges = bounds(data,e,"start")
    parents = [i for i in data if i!=A and data[i][2]+2*delta>data[A][2]]
    check(len(parents)==59,"age-free mass order")
    edges[A] = [(0,F(0),None)]
    for j in TARGET[1:]:
        edges[j] = [(i,x,y) for i,x,y in edges[j] if i!=A]
        if data[A][2]+2*delta>data[j][2]:
            edges[j].append((A,F(0),None))
    live, counts = screen(edges)
    print("erased 625 age, tolerance",e,"partial sizes absent A constraints",*counts)
    check(len(live)==4 and all(x[0][1:5]==(624,626,627,628) for x in live),
          "other targets")
    f = 1+(C-1)/(1-C**(-11))

    def box(i):
        t,u = data[i][:2]
        return t-e*u,t+e*u

    def wind(i,upper):
        _,_,m,l,_,tau = data[i]
        h = delta if upper else -delta
        z = 7+F(3,2)*l-2*tau+F(7,2)*h
        return F("4e-13")*root(LS/(4*PI*SIG*RS**2),upper)*pow10(z,upper)/((m-h)*10**7)

    rates = {i:(wind(i,False),wind(i,True)) for i in parents+[A]}
    totals = [0]*4
    results = []
    for vector,eta_low,eta_high in live:
        def step(i,j):
            dm = data[i][2]-data[j][2]
            check(dm>2*delta,"positive loss")
            return ((dm-2*delta)/(eta_high*rates[i][1]),
                    (dm+2*delta)/(eta_low*rates[i][0]))

        for i in parents:
            totals[0]+=1
            p = dict(zip(TARGET,vector))
            p[A] = i
            ta,tb = box(i)
            dmin,dmax = step(i,A)
            left,right = ta+dmin,tb+dmax
            # If A is a parent of B or C, the same unknown t_A must work.
            for k in (630,631):
                if p[k]==A:
                    small,large = step(A,k)
                    left=max(left,box(k)[0]-large)
                    right=min(right,box(k)[1]-small)
            if left>right:
                continue
            totals[1]+=1
            # Eleven preceding capped steps, nonnegative initial time, as in
            # parents.py. This rejects roots too early to reach the new age.
            if left>f*tb:
                continue
            totals[2]+=1
            # Every pair of successive edges still has to respect growth.
            times={j:(left,right) if j==A else box(j) for j in set(p)|set(p.values())}
            if any(times[k][0]-times[j][1] > C*(times[j][1]-times[p[j]][0])
                   for k,j in p.items() if j in p):
                continue
            totals[3]+=1
            v=tuple(p[j] for j in TARGET)
            results.append(v)
            print("age-free parents",v,"age 625 necessary outer [yr]",
                  f"{float(left):.3f}", f"{float(right):.3f}")
    print("vectors before A edges, shared age, history, growth",*totals)
    check(set(results)=={(i,624,626,627,628,629,630) for i in (624,629)},
          ("age-free vectors",results))


def main(table):
    print("dainuofei | OpenAI Codex (GPT-6) | CC BY 4.0")
    data=read(table)
    print("Table 1 SHA-256",DIGEST)
    for e in (F(1,2),F(1)):
        erased(data,e)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("table",type=Path)
    main(cli.parse_args().table)
