"""Compare own eps_exact.csv with the original record's eps_quad.csv (read only; original code not run).
Usage: python compare_quad.py eps_exact.csv ORIGINAL_eps_quad.csv"""
import csv, sys
nm={'circular':'circ','alpha1.32':'a1.32'}
theirs={(nm.get(r['model'],r['model']),float(r['gamma']),float(r['x'])):(float(r['eps_exact']),float(r['Einvsqrt'])/float(r['Erhobeta_quad'])) for r in csv.DictReader(open(sys.argv[2]))}
mine={(r['model'],float(r['gamma']),float(r['x'])):(float(r['eps']),float(r['upper_const'])) for r in csv.DictReader(open(sys.argv[1]))}
common=[k for k in mine if k in theirs]
print("common cells:",len(common))
print("max rel diff eps: %.2e"%max(abs(mine[k][0]/theirs[k][0]-1) for k in common))
print("max rel diff upper constant: %.2e"%max(abs(mine[k][1]/theirs[k][1]-1) for k in common))
