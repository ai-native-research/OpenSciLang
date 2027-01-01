"""Cross-check ZL3b page-header metadata against Layfield and Davis (2026).

Run python check_collation.py ZL3b-n.txt > collation.csv
Collation source: https://doi.org/10.4000/16k0a
'Quire/Bifolio Breakdown for the Voynich Manuscript', pp. 11-12.
This checks header membership before any paragraph-token threshold.
"""
import csv
import hashlib
from pathlib import Path
import re
import sys
from collections import defaultdict

# First/last numbered leaves of each extant gathering; pair from outside in.
limits = dict(zip("ABCDEFGHIJKLMNOQST", [
    (1,8), (9,16), (17,24), (25,32), (33,40), (41,48), (49,56), (57,66),
    (67,68), (69,70), (71,72), (73,74), (75,84), (85,86), (87,90),
    (93,96), (99,102), (103,116)
]))
missing = {12, *range(59,65), 74, 109, 110}
expected = {n:(q, str(1+min(n-lo, hi-n))) for q,(lo,hi) in limits.items()
            for n in range(lo,hi+1) if n not in missing}
data = Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(data).hexdigest() == 'bf5b6d4ac1e3a51b1847a9c388318d609020441ccd56984c901c32b09beccafc'
headers = defaultdict(list)
for line in data.decode("latin1").splitlines():
    match = re.match(r'<f([0-9]+)([rv][0-9]?)>\s+<!',line)
    if not match:
        continue
    n = int(match[1])
    m = dict(re.findall(r'\$([A-Z])=(.)', line))
    assert (m["Q"],m["B"]) == expected[n], line
    headers[n].append((match[2], ''.join(m.get(c,'-') for c in "ILH")))
assert set(headers)==set(expected)
writer = csv.writer(sys.stdout,lineterminator='\n')
writer.writerow(['quire','sheet','leaf','conjoint_or_missing','header_ILH','eligible_before_length_filter'])
for n,(q,b) in expected.items():
    partner=sum(limits[q])-n
    writer.writerow([q,b,n,str(partner) if partner in headers else 'missing'+str(partner),
        ' '.join(k+'='+v for k,v in headers[n]),
        ' '.join(k for k,v in headers[n] if v in ('HA1','BB2','SB3'))])
