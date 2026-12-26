"""Make a table from hess_out.jsonl.  Usage: python summarize.py hess_out.jsonl"""
import json
import sys

rows = [json.loads(l) for l in open(sys.argv[1], encoding="utf-8") if l.strip()]
print("| name | n | faces | verts | vars | rank | tangent | dof mod gauge | S (this program) | S - S_json | "
      "KKT rel | min eig | 2nd eig | max eig | #neg | no-curv #neg | lam-shift | h-shift | curve ratio range |")
for r in rows:
    ratios = [q for c in r["curves"] for q in c["ratio"] if q is not None]
    print(f"| {r['name']} | {r['n']} | {r['faces']} | {r['vertices']} | {r['vars']} | {r['rank']} | "
          f"{r['tangent_dim']} | {r['dof_mod_gauge']} | {r['S']:.13f} | {r['S'] - r['S_json']:+.1e} | "
          f"{r['kkt_rel']:.1e} | {r['eig_min'][0]:.5f} | {r['eig_min'][1]:.5f} | {r['eig_max']:.4f} | "
          f"{r['n_neg']} | {r['no_curv_n_neg']} | {r.get('eig_shift_lam2', 0):.1e} | {r['eig_shift_h']:.1e} | "
          f"{min(ratios):.5f}-{max(ratios):.5f} |")
