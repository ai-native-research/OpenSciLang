#!/usr/bin/env python3
"""Test extra positive steps over any of the five printed intervals to 630.
Original work by dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/
Python 3.9+, free_eta.py and the IOP table. Fractions and outward exponent bounds.
This test requires a shape restriction for unprinted surfaces. See JOINT.md.
"""
import argparse
from fractions import Fraction as F
from pathlib import Path

from free_eta import DIGEST, G, MS, RS, MICRO, check, pow10, read, root

DELTA, CAP = MICRO/2, F(6, 5)


def w(data, i, upper):
    _, _, m, l, g, _ = data[i]
    h = DELTA if upper else -DELTA
    p = pow10(2+l-g/2+3*h/2, upper)/100
    return F("4e-13")*root(G*MS/(m-h), upper)*p/RS


def span(data, i, j, upper):
    t, u = data[i][:2]
    s, v = data[j][:2]
    return s-t+(u+v)/2*(1 if upper else -1)


def exposure(data, first, last, upper):
    # Extreme sum of w_i*(t_{i+1}-t_i), one age error per shared row.
    rates = {i:w(data,i,upper) for i in range(first,last)}
    total = sum(v*(data[i+1][0]-data[i][0]) for i,v in rates.items())
    error = sum(abs(rates.get(i-1,0)-rates.get(i,0))*data[i][1]/2
                for i in range(first,last+1))
    return total+error if upper else total-error


def main(table):
    print("dainuofei | OpenAI Codex (GPT-6) | CC BY 4.0")
    data = read(table)
    print("Table 1 SHA-256",DIGEST)
    # Consider the LAST printed interval containing at least one hidden state.
    # For each of the first four, the next interval is then a single step.
    chain = (624,626,627,628,629,630)
    ratios = []
    for i,j,k in zip(chain,chain[1:],chain[2:]):
        need = span(data,j,k,False)*(1/CAP+1/CAP**2)
        ratios.append(need/span(data,i,j,True))
    check(min(ratios)>F("1.52"),"early hidden steps")
    print("last split among first four: required/available >=",
          *(f"{float(x):.10f}" for x in ratios))

    # No skipped states on the calibration segment or the two steps after 630.
    # A common positive eta is sufficient. The absolute constants in w cancel.
    lower = (data[614][2]-data[619][2]-MICRO)/exposure(data,614,619,True)
    check(lower>F("8.69986287"),"eta lower")
    base = exposure(data,628,632,False)
    slack = data[628][2]-data[632][2]+MICRO-lower*base
    # If 629->630 is split, let y denote the last step and v the total.
    # z=t631-t630 <= CAP*y, y <= CAP*(v-y).  Minimize y*(v-y)
    # over the resulting interval by checking its endpoints.
    v = span(data,629,630,False)
    y = span(data,630,631,False)/CAP
    check(0<y<CAP*v/(1+CAP), "positive last substep")
    product = min(y*(v-y),CAP*v*v/(1+CAP)**2)
    # At each hidden start in 628->629 or 629->630, assume L/sqrt(g)
    # is no lower than at that interval's printed start. Earlier substeps
    # cannot reduce the exposure. The last substep alone incurs this cost.
    extra = (lower*w(data,629,False))**2*product/(2*(data[629][2]+DELTA))
    check(0 < slack < F("0.135")*MICRO < F("0.151")*MICRO < extra,
          "monotone hidden step exclusion")
    print("eta lower from 614..619",f"{float(lower):.12f}",
          "min product [yr^2]", f"{float(product):.5e}")
    print("628..632, allowed extra, required extra, excess [micro-Msun]",
          *(f"{float(x/MICRO):.10f}" for x in (slack,extra,extra-slack)))


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("table", type=Path)
    main(cli.parse_args().table)
