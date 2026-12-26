#!/usr/bin/env python3
"""Recheck the printed counterexample and the conditional extensions.
Original work by dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/
Python 3.9+, adjacent modules, standard library. No disk output. Use --quick
for a table-only test. Otherwise, the IOP table, arXiv v1 source and ZAMS grid
are read over HTTPS unless provided locally. The original contribution is
read as data from the repository or --original. No downloaded code is run.
"""
import argparse
from collections import defaultdict
from contextlib import redirect_stdout
from decimal import Decimal, localcontext
from hashlib import sha256
from io import StringIO
from pathlib import Path

import audit
import bands
import compare
import erased
import free_eta
import hidden
import joint
import joint_bands
import mixture
import parents
import release
import rounding
import timing
import zams

HERE = Path(__file__).resolve().parent
LEGACY = HERE.parent / "legacy-6968db49bd6a" / "original.json"
FROZEN = {
    "plan.md": "05f84afe78f58a14b9fac2906db046c889db830c087607afd7299c0f98dcdad1",
    "audit.py": "f791b2dca8855b7ac7312fc07a9ab3a7a4f930a7aeefd5b9789f9a3b347987a4",
    "before.txt": "9c1b56bb536101f69b6d777612396babecbd262b5195d907bbc8b7d5ddc455c0",
}


class Table:
    """Read the same verified input once. Individual checks parse it separately."""
    def __init__(self, path):
        self.raw = compare.get(path, audit.URL, audit.SHA)
        bands.check(len(self.raw)==1289007, "IOP table size")

    def read_bytes(self):
        return self.raw


def printed_rows(table):
    """Cross-check all collisions and changes of sign without using a model."""
    groups, ages, _ = bands.read(table)
    lines = table.read_bytes().splitlines()
    seen, collisions, backwards, mass_gain = defaultdict(list), [], [], []
    mass, beta = {}, {}
    for track, ids in groups.items():
        for i in ids:
            f = lines[i-1].decode("ascii").split()
            bands.check(len(f)==7 and f[0]==track and
                        Decimal(f[1].replace("D","E"))==ages[i], "row alignment")
            mass[i],beta[i] = Decimal(f[5]),Decimal(f[6])
            prior = seen[(track,ages[i])]
            collisions.extend((k,i) for k in prior)
            prior.append(i)
        for i,j in zip(ids,ids[1:]):
            if ages[j]<ages[i]:
                backwards.append((i,j))
            if mass[j]>mass[i]:
                mass_gain.append((i,j))
    bands.check(len(mass)==19510 and len(groups)==10 and len(collisions)==6,
                "printed counts")
    bands.check(backwards==mass_gain==[(625,626)] and (625,630) in collisions,
                "printed counterexample")
    bands.check(ages[625]==2328205000 and
                (beta[625],beta[630])==(Decimal("0.319193"),Decimal("0.316329")),
                "printed beta values")
    print("rows, tracks, repeated age pairs",len(mass),len(groups),collisions)
    print("age decreases",backwards,"mass increases",mass_gain)
    print("625 and 630: printed age [yr]",ages[625],
          "betas", beta[625],beta[630],"difference",beta[625]-beta[630])
    print("printed losses [micro-Msun]",
          [int((mass[i]-mass[j])*10**6) for i,j in
           ((624,625),(624,626),(626,627),(627,628),(628,629),(629,630))])


def first_pass(table):
    # Replay the frozen audit functions in their original order without a
    # second download. Do this before consulting any of the legacy material.
    for name,digest in FROZEN.items():
        bands.check(sha256((HERE/name).read_bytes()).hexdigest()==digest,
                    "changed frozen file: "+name)
    out = StringIO()
    with localcontext() as ctx, redirect_stdout(out):
        ctx.prec = 36
        print("IOP bytes", len(table.raw), "SHA256", sha256(table.raw).hexdigest())
        groups = audit.parse(table.raw)
        keys = audit.scan(groups)
        target = Decimal("1.5")
        a,b = [r for _,r in next(k for k in keys if k[0][1].track==target)]
        rows = groups[target]
        audit.order_checks(rows,a,b)
        ref = audit.pairs(groups[Decimal("1.0")])
        outside = [(x,y) for x,y in audit.pairs(rows) if y.line<624 or x.line>631]
        eta = audit.controls(groups,ref,outside)
        audit.alternatives({r.line:r for r in rows},outside,eta)
        audit.witness_branch(rows,eta)
        audit.witness_ties(groups[Decimal("15.0")],eta,ref)
    bands.check(out.getvalue().encode("utf-8")==(HERE/"before.txt").read_bytes(),
                "first-pass output differs from before.txt")
    print("plan.md, audit.py and before.txt SHA-256 OK. First-pass output matches.")
    return groups


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--table", type=Path, help="local unmodified IOP Table 1")
    cli.add_argument("--tex", type=Path, help="arXiv v1 tar.gz, used without extraction")
    cli.add_argument("--original", type=Path, default=LEGACY, help="legacy original.json")
    speed = cli.add_mutually_exclusive_group()
    speed.add_argument("--quick", action="store_true", help="only the IOP table is needed")
    speed.add_argument("--pair", action="store_true", help="final joint test for 1.0 and 1.5 only")
    release.options(cli)
    args = cli.parse_args()
    print("Claret & Torres (2025), Table 1 revision1. Independent numerical checks.")
    print("Original work by dainuofei with OpenAI Codex (GPT-6). CC BY 4.0.")
    print("https://creativecommons.org/licenses/by/4.0/")
    print("Journal DOI 10.3847/2515-5172/ae244d. MESA r7385 DOI 10.5281/zenodo.2630724.")
    print("Approximate displayed limits. No stellar evolution or beta calculation.")
    args.table = Table(args.table)
    print("\n== Table 1 and first pass ==")
    printed_rows(args.table)
    groups = first_pass(args.table)
    if not args.quick:
        print("\n== comparison after first pass ==")
        compare.compare(groups,args.original,args.tex)
    print("\n== growth ceiling without a wind law ==")
    timing.all_tracks(groups)
    timing.inserted(groups[Decimal("1.5")])
    for module in (parents,free_eta,erased,hidden):
        print("\n==",module.__name__,"==",flush=True)
        module.main(args.table)
    if args.quick:
        print("Table-only checks passed. See README.md for the full scope.")
        return
    for module in (mixture,rounding,bands):
        print("\n==",module.__name__,"==",flush=True)
        module.main(args.table)
    print("\n== earlier joint solution with the growth ceiling alone ==")
    with localcontext() as ctx:
        ctx.prec = 90
        joint.run(groups)
    grid = release.grid_rows(args.zip,args.zams)
    for module,precision in ((zams,60),(joint_bands,80)):
        print("\n==",module.__name__,"==",flush=True)
        with localcontext() as ctx:
            ctx.prec = precision
            module.run(args,grid)


if __name__ == "__main__":
    main()
