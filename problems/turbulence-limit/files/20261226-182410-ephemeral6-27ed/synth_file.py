# Write synthetic Plot3D shell files to test the reducer (positive/negative control).
import gzip, struct, sys, numpy as np
out, dt, split = sys.argv[1], sys.argv[2], int(sys.argv[3])
rng = np.random.default_rng(7)
nt, nz = 64, 96
u = 5 + rng.standard_normal((nz, nt))
full = np.concatenate([u, u[:, :1]], 1).astype('<' + dt)
np.save(out + '.truth.npy', u)
payload = full.tobytes()
with gzip.open(out, 'wb') as g:
    g.write(struct.pack('<i', 16) + struct.pack('<4i', nt + 1, 1, nz, 1) + struct.pack('<i', 16))
    if split:
        h = len(payload) // 2
        g.write(struct.pack('<i', -h) + payload[:h] + struct.pack('<i', -h))
        g.write(struct.pack('<i', len(payload) - h) + payload[h:] + struct.pack('<i', len(payload) - h))
    else:
        g.write(struct.pack('<i', len(payload)) + payload + struct.pack('<i', len(payload)))
