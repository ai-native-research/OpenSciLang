#!/usr/bin/env python3
"""Hydrogen-arrangement study for TIP4P-type water clusters at a fixed oxygen network.
固定氧原子网络，重排氢键方向（反转氢键环或链），再刚性松弛，比较能量。

Energy model and rigid shape are those of problems/ice/tools/water.py (TIP4P, TIP4P/2005, TIP4P/Ice);
this file re-implements energy, gradient and the same L-BFGS rigid-body relaxation with numpy for speed.
Final numbers must be re-checked with water.py check.

  python hflip.py control FILE...                 compare energy with water.py's pure-Python energy
  python hflip.py sample FILE --flips K --n S --seed X --out PREFIX
        S random arrangements (each: K random ring/chain flips on the bond graph), all relaxed
  python hflip.py greedy FILE --rounds R --tries T --seed X --out OUT
        greedy descent: try T random flips per round, keep the best improvement (relaxed)
"""
import argparse, json, math, sys, time
from pathlib import Path
import numpy as np

OH, ANGLE, COULOMB = 0.9572, math.radians(104.52), 1389.3526


def from_sigma(q, d, kelvin, sigma):
    e = 4 * kelvin * 0.00831446262
    return q, d, e * sigma ** 12, e * sigma ** 6


MODELS = {"tip4p": (0.52, 0.15, 2510400.0, 2552.24), "tip4p-2005": from_sigma(0.5564, 0.1546, 93.2, 3.1589),
          "tip4p-ice": from_sigma(0.5897, 0.1577, 106.1, 3.1668)}
NEAR = 3.5


def read(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    n = int(lines[0])
    named = [w[6:] for w in lines[1].split() if w.startswith("model=")]
    xyz = np.array([[float(x) for x in r.split()[1:4]] for r in lines[2:2 + n]])
    return (named[0] if named else "tip4p"), xyz.reshape(-1, 3, 3)


def write(path, mols, comment):
    rows = [f"{a} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}" for m in mols for a, p in zip("OHH", m)]
    Path(path).write_text("\n".join([str(3 * len(mols)), comment] + rows) + "\n", encoding="utf-8")


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def rigid(mols):
    o = mols[:, 0]
    u, v = unit(mols[:, 1] - o), unit(mols[:, 2] - o)
    z, x = unit(u + v), unit(u - v)
    c, s = OH * math.cos(ANGLE / 2), OH * math.sin(ANGLE / 2)
    return np.stack([o, o + c * z + s * x, o + c * z - s * x], axis=1)


def sites(mols, model):
    q, d = MODELS[model][:2]
    o = mols[:, 0]
    z = unit(mols[:, 1] + mols[:, 2] - 2 * o)
    pos = np.stack([mols[:, 1], mols[:, 2], o + d * z], axis=1)  # H, H, M
    return pos, np.array([q, q, -2 * q])


def energy_grad(mols, model):
    """Energy (kJ/mol) and gradient w.r.t. shift and small rotation about O of each molecule (as water.py)."""
    a12, c6 = MODELS[model][2:]
    n = len(mols)
    o = mols[:, 0]
    d = o[:, None, :] - o[None, :, :]
    r2 = (d ** 2).sum(-1)
    iu = np.triu_indices(n, 1)
    mask = np.zeros((n, n), bool)
    mask[iu] = True
    r2s = np.where(mask, r2, 1.0)
    r6 = 1 / r2s ** 3
    elj = np.where(mask, a12 * r6 * r6 - c6 * r6, 0.0)
    g = np.where(mask, (12 * a12 * r6 * r6 - 6 * c6 * r6) / r2s, 0.0)
    g = g + g.T
    f_o = (g[:, :, None] * d).sum(1)  # force on O
    pos, q = sites(mols, model)
    P = pos.reshape(-1, 3)
    Q = np.tile(q, n)
    mol = np.repeat(np.arange(n), 3)
    D = P[:, None, :] - P[None, :, :]
    R2 = (D ** 2).sum(-1)
    other = mol[:, None] != mol[None, :]
    R2s = np.where(other, R2, 1.0)
    R = np.sqrt(R2s)
    E = np.where(other, COULOMB * Q[:, None] * Q[None, :] / R, 0.0)
    total = elj.sum() + 0.5 * E.sum()
    F = ((E / R2s)[:, :, None] * D).sum(1).reshape(n, 3, 3)  # force on H,H,M
    ftot = f_o + F.sum(1)
    torque = np.cross(pos - o[:, None, :], F).sum(1)
    grad = np.concatenate([-ftot, -torque], axis=1).ravel()
    return total, grad


def moved(mols, step):
    step = step.reshape(-1, 6)
    t, w = step[:, :3], step[:, 3:]
    ang = np.linalg.norm(w, axis=1)
    o = mols[:, 0] + t
    out = np.empty_like(mols)
    out[:, 0] = o
    safe = np.where(ang > 1e-14, ang, 1.0)
    nvec = w / safe[:, None]
    c, s = np.cos(ang)[:, None], np.sin(ang)[:, None]
    for h in (1, 2):
        v = mols[:, h] - mols[:, 0]
        along = (nvec * v).sum(1, keepdims=True)
        rot = v * c + np.cross(nvec, v) * s + nvec * along * (1 - c)
        rot = np.where((ang > 1e-14)[:, None], rot, v)
        out[:, h] = o + rot
    return out


def relax(mols, model, tol=1e-4, limit=4000):
    """Same L-BFGS as water.py descend (memory 20, Armijo backtracking, step cap 0.2)."""
    place = rigid(mols)
    e, g = energy_grad(place, model)
    old = []
    for _ in range(limit):
        if np.abs(g).max() < tol:
            break
        dd, alphas = -g, []
        for s, y, r in reversed(old):
            a = r * s.dot(dd)
            alphas.append(a)
            dd = dd - a * y
        if old:
            s, y, r = old[-1]
            dd = dd / (r * y.dot(y))
        for (s, y, r), a in zip(old, reversed(alphas)):
            b = r * y.dot(dd)
            dd = dd + (a - b) * s
        slope = dd.dot(g)
        if slope >= 0:
            dd, old, slope = -g, [], -g.dot(g)
        size = min(1.0, 0.2 / np.abs(dd).max())
        while size > 1e-12:
            step = size * dd
            new = moved(place, step)
            e2, g2 = energy_grad(new, model)
            if e2 <= e + 1e-4 * size * slope + 1e-10:
                break
            size /= 2
        else:
            break
        y = g2 - g
        sy = step.dot(y)
        if sy > 1e-12:
            old = old[-19:] + [(step, y, 1 / sy)]
        place, e, g = new, e2, g2
    return place, e, np.abs(g).max()


# ---------- hydrogen-bond graph ----------

def assign(mols):
    """For each molecule and each of its two H: index of the acceptor (O-O<3.5, O-H...O > 150 deg) or -1."""
    n = len(mols)
    o = mols[:, 0]
    acc = -np.ones((n, 2), int)
    cos30 = math.cos(math.radians(30))
    for i in range(n):
        for k in (0, 1):
            h = mols[i, k + 1]
            best, bd = -1, 9.0
            for j in range(n):
                if j == i:
                    continue
                dist = np.linalg.norm(o[i] - o[j])
                if dist < NEAR:
                    a, b = unit(o[i] - h), unit(o[j] - h)
                    if a.dot(b) < -cos30 and dist < bd:
                        best, bd = j, dist
            acc[i, k] = best
    return acc


def build(mols, acc, free, only=None):
    """Geometry from an assignment: bonded H point to the acceptor O, dangling H along the stored direction.
    With only, rebuild just these molecules and keep the others as they are."""
    o = mols[:, 0]
    out = mols.copy()
    for i in (range(len(mols)) if only is None else only):
        dirs = []
        for k in (0, 1):
            j = acc[i, k]
            dirs.append(unit(o[j] - o[i]) if j >= 0 else free[i, k])
        a, b = dirs
        z = a + b
        if np.linalg.norm(z) < 0.2:
            z = z + np.cross(a, [0.3, 0.5, 0.8])
        z = unit(z)
        x = a - b
        x = x - z * x.dot(z)
        if np.linalg.norm(x) < 1e-6:
            x = np.cross(z, [0.3, 0.5, 0.8])
        x = unit(x)
        c, s = OH * math.cos(ANGLE / 2), OH * math.sin(ANGLE / 2)
        out[i] = [o[i], o[i] + c * z + s * x, o[i] + c * z - s * x]
    return out


def neighbours_of(mols):
    o = mols[:, 0]
    d = np.linalg.norm(o[:, None] - o[None], axis=-1)
    return [list(np.where((d[i] < NEAR) & (d[i] > 0))[0]) for i in range(len(o))]


def dangling_direction(mols, i, partners):
    """A free direction for a new dangling H: away from the bonded neighbours."""
    o = mols[:, 0]
    v = sum(unit(o[j] - o[i]) for j in partners)
    if np.linalg.norm(v) < 1e-6:
        return unit(np.array([0.3, 0.5, 0.8]))
    return unit(-v)


def random_flip(mols, acc, free, rng, near, rings_only=False):
    """One random move on the bond graph: follow donor->acceptor bonds from a random molecule.
    Ring: the walk returns to a visited molecule; reverse that ring.  Chain: the walk is started at a molecule
    with a dangling H and walked backwards (towards donors); ends at a molecule ... (see below).
    Returns new (acc, free) and a description, or None."""
    n = len(acc)
    acc, free = acc.copy(), free.copy()
    if rings_only or rng.random() < 0.5:
        # ring: walk forward along donated bonds
        start = rng.integers(n)
        path, seen = [start], {start: 0}
        while True:
            outs = [j for j in acc[path[-1]] if j >= 0]
            if not outs:
                return None
            nxt = outs[rng.integers(len(outs))]
            if nxt in seen:
                ring = path[seen[nxt]:]
                break
            seen[nxt] = len(path)
            path.append(nxt)
            if len(path) > 4 * n:
                return None
        if len(ring) < 3:
            return None
        k = len(ring)
        new = acc.copy()
        for a in range(k):
            i, to, frm = ring[a], ring[(a + 1) % k], ring[a - 1]
            h = list(acc[i]).index(to)
            new[i, h] = frm
        return new, free, ("ring", k), list(ring)
    # chain: start at a molecule with a dangling H, walk backwards along bonds (to its donors)
    dang = [(i, k) for i in range(n) for k in (0, 1) if acc[i, k] < 0]
    if not dang:
        return None
    end, hk = dang[rng.integers(len(dang))]
    path, seen = [end], {end}
    length = rng.integers(1, 9)
    for _ in range(length):
        donors = [i for i in range(n) if path[-1] in acc[i] and i not in seen]
        if not donors:
            break
        nxt = donors[rng.integers(len(donors))]
        path.append(nxt)
        seen.add(nxt)
    if len(path) < 2:
        return None
    # path: end <- p1 <- p2 ... <- u0 (u0 = path[-1] donates to path[-2])
    new, nfree = acc.copy(), free.copy()
    new[end, hk] = path[1]
    for a in range(1, len(path) - 1):
        i = path[a]
        h = list(acc[i]).index(path[a - 1])
        new[i, h] = path[a + 1]
    u0 = path[-1]
    h = list(acc[u0]).index(path[-2])
    new[u0, h] = -1
    # partners of u0 after the move: its acceptors, and its donors
    partners = [j for j in new[u0] if j >= 0] + [i for i in range(n) if u0 in new[i]]
    nfree[u0, h] = dangling_direction(mols, u0, partners)
    return new, nfree, ("chain", len(path)), list(path)


def free_dirs(mols):
    return unit(mols[:, 1:] - mols[:, :1])


def check_rules(acc):
    """Each pair bonded at most once and no molecule donates twice to the same acceptor."""
    for i, (a, b) in enumerate(acc):
        if a >= 0 and a == b:
            return False
        for j in (a, b):
            if j >= 0 and i in acc[j]:
                return False
    return True


# ---------- commands ----------

def cmd_control(files):
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    for f in files:
        model, mols = read(f)
        e, g = energy_grad(rigid(mols), model)
        print(f"{Path(f).name}: model {model} n {len(mols)} E(numpy) {e:.4f} max|grad| {np.abs(g).max():.2e}")


def cmd_sample(a):
    model, mols = read(a.file)
    mols = rigid(mols)
    rng = np.random.default_rng(a.seed)
    near = neighbours_of(mols)
    acc0 = assign(mols)
    free0 = free_dirs(mols)
    e0 = relax(mols, model)[1]
    res = {"file": Path(a.file).name, "model": model, "n": len(mols), "E_start_relaxed": e0, "runs": []}
    print(f"start {res['file']} E relaxed {e0:.4f}", flush=True)
    best = None
    for s in range(a.n):
        acc, free, moves, changed = acc0, free0, [], set()
        while len(moves) < a.flips:
            r = random_flip(mols, acc, free, rng, near, a.rings_only)
            if r is None:
                continue
            if not check_rules(r[0]):
                continue
            acc, free, m, ch = r
            moves.append(m)
            changed |= set(ch)
        t = time.time()
        start = build(mols, acc, free, sorted(changed))
        place, e, force = relax(start, model)
        same = int((assign(place) == acc).all())
        res["runs"].append({"sample": s, "E": e, "force": float(force), "flips": len(moves), "kept_assignment": same,
                            "seconds": round(time.time() - t, 1)})
        print(f"  sample {s} E {e:.4f} dE {e - e0:+.3f} force {force:.1e} kept {same} {time.time() - t:.1f}s", flush=True)
        if best is None or e < best[0]:
            best = (e, place)
    write(a.out + "-best.xyz", best[1], f"model={model} n={len(mols)} E={best[0]:.6f} kJ/mol best of {a.n} random H arrangements")
    Path(a.out + ".json").write_text(json.dumps(res, indent=1), encoding="utf-8")


def cmd_greedy(a):
    model, mols = read(a.file)
    rng = np.random.default_rng(a.seed)
    place, e, _ = relax(rigid(mols), model)
    near = neighbours_of(place)
    log = {"file": Path(a.file).name, "model": model, "n": len(mols), "E_start_relaxed": e, "rounds": []}
    print(f"start {log['file']} E relaxed {e:.4f}", flush=True)
    t0 = time.time()
    for rnd in range(a.rounds):
        acc, free = assign(place), free_dirs(place)
        tried, best = 0, None
        while tried < a.tries:
            r = random_flip(place, acc, free, rng, near, a.rings_only)
            if r is None or not check_rules(r[0]):
                continue
            tried += 1
            nacc, nfree, m, changed = r
            q, eq, fq = relax(build(place, nacc, nfree, changed), model, tol=a.screen)
            if best is None or eq < best[0]:
                best = (eq, q, m)
        q, eq, fq = relax(best[1], model)
        gain = eq - e
        log["rounds"].append({"round": rnd, "best_try_E": eq, "move": best[2], "gain": gain, "accepted": bool(gain < -1e-3),
                              "seconds": round(time.time() - t0)})
        print(f"  round {rnd} best of {a.tries}: {eq:.4f} ({gain:+.3f}) {best[2]} {time.time() - t0:.0f}s", flush=True)
        if gain < -1e-3:
            place, e = q, eq
            write(a.out, place, f"model={model} n={len(mols)} E={e:.6f} kJ/mol H rearranged from {log['file']}")
        if time.time() - t0 > a.seconds:
            break
    log["E_final"] = e
    Path(a.out + ".json").write_text(json.dumps(log, indent=1), encoding="utf-8")
    if not Path(a.out).exists():
        write(a.out, place, f"model={model} n={len(mols)} E={e:.6f} kJ/mol relaxed start, no improvement")


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="do", required=True)
    c = sp.add_parser("control"); c.add_argument("files", nargs="+")
    s = sp.add_parser("sample"); s.add_argument("file"); s.add_argument("--flips", type=int, default=40)
    s.add_argument("--n", type=int, default=10); s.add_argument("--rings-only", action="store_true"); s.add_argument("--seed", type=int, default=1); s.add_argument("--out", required=True)
    g = sp.add_parser("greedy"); g.add_argument("file"); g.add_argument("--rounds", type=int, default=20)
    g.add_argument("--tries", type=int, default=20); g.add_argument("--seed", type=int, default=1)
    g.add_argument("--seconds", type=float, default=1800); g.add_argument("--screen", type=float, default=1e-2)
    g.add_argument("--rings-only", action="store_true"); g.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.do == "control":
        cmd_control(a.files)
    elif a.do == "sample":
        cmd_sample(a)
    else:
        cmd_greedy(a)


if __name__ == "__main__":
    main()
