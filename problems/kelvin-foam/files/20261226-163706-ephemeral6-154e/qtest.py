import sys, json
import numpy as np
import lift

def stretched(fn, M, outfn):
    """Negative control: apply x -> x M (row vectors) to a flat complex."""
    d = json.load(open(fn))
    d['lattice'] = (np.array(d['lattice']) @ M).tolist()
    d['vertices_xyz'] = (np.array(d['vertices_xyz']) @ M).tolist()
    json.dump(d, open(outfn, 'w'))
    return outfn

if __name__ == '__main__':
    for fn in sys.argv[1:]:
        lift.q_test(fn)
