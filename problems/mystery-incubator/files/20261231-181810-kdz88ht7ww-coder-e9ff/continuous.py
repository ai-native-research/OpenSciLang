"""Exact outer bounds, not estimates or fitted probabilities.
Malcolm, Cockrell & Brower (1993), Tables 2, 5 and 6.
https://downloads.regulations.gov/APHIS-2013-0043-4500/attachment_3.pdf
python continuous.py
"""
from fractions import Fraction as F
from itertools import product

def rows(n, perc):
    options = [[k for k in range(n+1) if (2*p-1)*n <= 200*k < (2*p+1)*n] for p in perc]
    return [r for r in product(*options) if sum(r)==n]

# Entries in order viridis, humistrata, syriaca, indeterminate
assert rows(133,(3,4,84,9)) == [(4,5,112,12)]
assert rows(114,(4,0,87,10)) == [(4,0,99,11)]
assert rows(19,(0,26,68,5)) == [(0,5,13,1)]
assert rows(19,(0,26,69,5)) == []
north = rows(629,(84,6,6,5))
assert min(r[0] for r in north) == 526
north_joint = [tuple(x+y for x,y in zip(w,e))
               for w in rows(623,(85,5,5,5)) for e in rows(6,(17,67,17,0))]
assert min(r[0] for r in north if r in north_joint) == 528
NM,NF = 449,197
assert (NM,NF)==(sum((31,4,10,221,56,15,42,62,8)),sum((15,3,3,80,23,4,30,34,5)))

def solve(required=526,west=15,florida=1,include_may=False):
    # The TX April sex denominators are smaller than LA (37,24).
    # For each sex using b potential V in western April, the maximal V rate
    # is attained by putting them in TX only, since b <= 16 < 17.
    # Relax specificity of V vs untyped and ignore any forced non-V elsewhere.
    best = (F(-1),)
    for a,b in product(range(6 if include_may else 1),range(4 if include_may else 1)):
        may = (F(a,5),F(b,3)) if include_may else (F(1),F(1))
        left = west-a-b
        if left<0: continue
        for i,j in product(range(left+1), range(florida+1)):
            early = (max(F(i,28),F(j,6)),max(F(left-i,17),F(florida-j,13)))
            # All weights allowed to be real. Start with best V proportion
            # in each sex. Replace May (or arbitrary remainder) by early
            # mass at least V loss per unit first. This greedy allocation
            # is optimal by exchanging a costlier unit for a cheaper one.
            base = tuple(map(max,zip(early,may)))
            costs = tuple(x-y for x,y in zip(base,early))
            slack = NM*base[0]+NF*base[1]-required
            if slack < 0: continue
            used = [0,0]
            for t in sorted((0,1),key=costs.__getitem__):
                cap = (NM,NF)[t]
                used[t] = cap if not costs[t] else min(cap,slack/costs[t])
                slack -= used[t]*costs[t]
            best=max(best,(sum(used),tuple(used),early,(i,left-i,j,florida-j,a,b)))
    return best

if __name__=='__main__':
    for required,west,florida in [(526,15,1),(528,15,1),(526,16,0),(526,14,2),(526,16,1)]:
        for inc in (False,True):
            val,*witness=solve(required,west,florida,inc)
            print('V minimum, western and Florida budgets, May allowed',required,west,florida,inc)
            print('early max',val,'remainder min',NM+NF-val,'witness',witness)

def ceiling(west=15,florida=1,male_cap=5,female_cap=3):
    # Enumerate possible May V counts. Candidate cells not used in the
    # mixture can carry potential V that have no effect on the bound.
    best=(F(-1),)
    for a,b in product(range(male_cap+1),range(female_cap+1)):
        left=west-a-b
        if left<0: continue
        for i,j in product(range(left+1), range(florida+1)):
            mx=max(F(i,28),F(j,6),F(a,5))
            fx=max(F(left-i,17),F(florida-j,13),F(b,3))
            best=max(best,(NM*mx+NF*fx,(mx,fx),(i,left-i,j,florida-j,a,b)))
    return best

if __name__=='__main__':
    for inc in (False,True):
        val,*witness=solve(528,14,2,inc)
        print('V minimum 528, budgets 14/2, May allowed',inc)
        print('early max',val,'remainder min',NM+NF-val,'witness',witness)
    for m in range(6):
        for f in range(4):
            val,*witness=ceiling(15,1,m,f)
            print('May male/female caps',m,f,'maximum V',val,float(val),'witness',witness)
    for west in range(4,8):
        print('Western budget',west,'Florida budget 1, maximum V',ceiling(west,1))

# Regression checks and a hypothetical mixture, not field observations.
assert solve()[0] == F(26621,85)
assert 646-solve(include_may=True)[0] == F(34199,85)
assert solve(528,14,2)[0] == F(10943,34)
assert ceiling(male_cap=3)[0] == F(2332,5)
assert ceiling(male_cap=4,female_cap=2)[0] == F(7358,15)
assert ceiling(west=6)[0] == F(1544,3)
assert (528,35,35,31) in north and (528,35,35,31) in north_joint
assert 407+42 == NM and 121+76 == NF
assert (407+121,42*5//6,76+42//6) == (528,35,35+31+17)
assert ceiling(7,1,5,1)[0] == F(1544,3)
