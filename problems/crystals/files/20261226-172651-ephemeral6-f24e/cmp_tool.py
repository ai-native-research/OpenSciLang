"""Compare own Ewald (ewald.py) with the topic tool crystal.py (imported, full float precision) on saved JSON files."""
import sys, importlib.util, json
import numpy as np
spec = importlib.util.spec_from_file_location("crystal", sys.argv[1]); cr = importlib.util.module_from_spec(spec); spec.loader.exec_module(cr)
from ewald import best
for fn in sys.argv[2:]:
    cell, atoms = cr.load(fn)
    cf = [[float(x) for x in v] for v in cell]; af = [[float(x) for x in v] for v in atoms]
    e1, s1 = cr.best(cf, af)
    e2, s2 = best(np.array(cf), np.array(af))
    print(f"{fn}: crystal.py {e1:.12f}  own {e2:.12f}  diff {e2 - e1:+.1e}")
