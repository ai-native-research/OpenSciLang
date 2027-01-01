import csv,statistics as st,math
rows=list(csv.DictReader(open('blue531/scores.csv')))
assert len(rows)==len({(r['leaf'],r['side'],r['pair'],r['d']) for r in rows})==688
for r in rows:
 if r['E']:
  assert abs(float(r['E'])-float(r['facingE'])+float(r['controlE']))<1e-10
  assert abs(float(r['E'])-float(r['F'])+float(r['rho'])*float(r['S']))<1e-10
for p in ('YY','DY','YD','DD'):
 valid=[r for r in rows if r['pair']==p and r['d']=='1' and r['E']]
 a={int(r['leaf']):float(r['E']) for r in valid if r['group']=='A' and r['side']=='r'}
 named=[a[k] for k in (4,6,20)]
 others=[v for k,v in a.items() if k not in (4,6,20)]
 print('|'+p+'|'+''.join(f'{v:.5f}|' for v in named+[st.mean(named),st.mean(others)])+f'{len(others)}|{len(valid)}/86|')
