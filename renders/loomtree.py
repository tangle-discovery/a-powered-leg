"""The loom laid out flat, as it lies on its board: one trunk, every cable leaves it at right angles, each wire as long as in the leg. For the picture of the leg taken apart.
    python renders/loomtree.py      measures how far each wire's length is off
Lengths are the drawing's. The order of the branches is chosen for the picture; it is not the forming board's drawing."""
import json, os, re, sys, numpy as np
WIRE = re.compile(r"^(cable_|braid_)"); KEEP = re.compile(r"^(release|lever|adjuster|bracket|pclip|lining|screw|clip_screw|ribbon|wire_nipple|thigh|k4t)")      # these stay with the frame or the knee
def U(v): return v / max(np.linalg.norm(v), 1e-12)
def rings(V):                                                  # a tube of v2/loom.py: m rings of n points, then two caps
    N = len(V)
    for n in (9, 12, 16, 28):
        if (N - 2) % n: continue
        m = (N - 2) // n - 2
        if m < 3: continue
        R = V[:m * n].reshape(m, n, 3); c = R.mean(1); r = np.linalg.norm(R - c[:, None], axis=2)
        if r.std() < .02 * r.mean() + .01: return c, n
    return None
def base(pid): return re.sub(r"(_tail[ab]|_end)?(_\d+)?$", "", re.sub(r"(_tail[ab]|_end)_\d+$", lambda q: q.group(0), pid))
def path(L, za, zb, sa, sb, lane, r=7.):
    M = L
    for _ in range(6): P = path_(M, za, zb, sa, sb, lane, r); M += L - run(P)[-1]
    return P
def path_(L, za, zb, sa, sb, lane, r):                       # out on side sa, up the trunk, out on side sb; as long as L. Points and running length
    dz = abs(zb - za); up = np.sign(zb - za) or 1.; loss = (4 - np.pi) * r if dz > 2 * r else 0.; d = max((L + loss - dz) / 2, r + 1.)
    if dz <= 2 * r: P = np.array([[sa * L / 2, za], [-sa * L / 2, za]]); return P + [0, 0]          # a short lead crosses the trunk
    a = np.linspace(0, np.pi / 2, 14); P = [[sa * d, za]]
    P += [[lane + sa * r * (1 - np.sin(q)), za + up * r * (1 - np.cos(q))] for q in a]; P += [[lane + sb * r * (1 - np.cos(q)), zb - up * r * (1 - np.sin(q))] for q in a]; P += [[sb * d, zb]]
    return np.array(P, float)
def run(P): return np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
def tree(parts):
    """parts: {id: (V, N, [4x4 ...], material)}, mm. Gives {id: (V, N)} for the wires and {id: [4x4 ...]} for what sits on them, in the plane y = 0 (x across, z up)"""
    W = {}
    for i, (V, N, T, mat) in parts.items():
        if KEEP.match(i) or not WIRE.match(mat) or len(T) != 1: continue
        V = V @ T[0][:3, :3].T + T[0][:3, 3]; q = rings(V)
        if V[:, 2].max() > 500: continue                          # above the knee's axis: it stays with the knee
        if q: W[i] = (V, N @ T[0][:3, :3].T, *q)
    chains = {}                                                 # pieces of one wire, end to end
    for i in W:
        c = re.sub(r"_(taila|tailb|end)_(\d+)$", r"#\2", i); c = c if "#" in c else re.sub(r"_(\d+)$", r"#\1", c)
        if c not in chains and c.endswith("#1") and c[:-2] in W: c = c[:-2]
        chains.setdefault(c, []).append(i)
    full = {}
    for c, ids in chains.items():
        left = list(ids); left.sort(key=lambda i: -len(W[i][2])); o = [(left[0], 0)]; left = left[1:]
        P = lambda e: W[e[0]][2][::-1] if e[1] else W[e[0]][2]
        while left:
            best = min(((np.linalg.norm(P(o[-1])[-1] - W[i][2][-f]), 1, i, f) for i in left for f in (0, 1)), key=lambda q: q[0]); b2 = min(((np.linalg.norm(P(o[0])[0] - W[i][2][f - 1]), 0, i, f) for i in left for f in (0, 1)), key=lambda q: q[0])
            b = min(best, b2, key=lambda q: q[0])
            if b[0] > 2.: break
            o = o + [(b[2], b[3])] if b[1] else [(b[2], b[3])] + o; left.remove(b[2])
        for i in left: full[i] = [(i, 0)]                         # a piece that touches nothing goes alone
        full[c] = o
    line = {c: np.concatenate([(W[i][2][::-1] if f else W[i][2]) for i, f in o]) for c, o in full.items()}; Len = {c: run(P)[-1] for c, P in line.items()}
    cab = {}
    for c in line: cab.setdefault(c.split("#")[0], []).append(c)
    ends = []                                                    # every cable has two ends; those that would lie on each other move apart along the trunk
    for k, (g, cs) in enumerate(sorted(cab.items(), key=lambda q: -max(Len[c] for c in q[1]))):
        for c in cs:
            if (line[c][0] - line[c][-1])[2] > 0: line[c] = line[c][::-1]; full[c] = [(i, 1 - f) for i, f in full[c][::-1]]
        A, B = np.mean([line[c][0] for c in cs], 0), np.mean([line[c][-1] for c in cs], 0); w = 1.5 * len(cs) + 9.
        ends += [[g, 0, A[2], w], [g, 1, B[2], w]]
    lg = {g: min(Len[c] for c in cs) for g, cs in cab.items()}; zz = {(e[0], e[1]): e[2] for e in ends}; wid = {e[0]: e[3] for e in ends}
    flat = {g for g in cab if abs(zz[g, 1] - zz[g, 0]) < 40 or lg[g] < 90}; side = {}; use = {-1: 0., 1: 0.}      # a short lead lies straight across, under the trunk
    for e in sorted(ends, key=lambda e: e[2]):
        if e[0] in flat: side[e[0], e[1]] = -1 if e[1] else 1; use[-1] += e[3] / 2; use[1] += e[3] / 2; continue
        q = min((-1, 1), key=lambda q: use[q]); side[e[0], e[1]] = q; use[q] += e[3]
    z = {k: (zz[k[0], 0] + zz[k[0], 1]) / 2 if k[0] in flat else v for k, v in zz.items()}; rg = np.random.default_rng(1); z = {k: v + rg.normal(0, .5) for k, v in z.items()}
    for step in range(6000):                                     # neighbours on one side push each other away, but no wire is stretched
        worst = 0.
        for q in (-1, 1):
            E = sorted([k for k in z if side[k] == q], key=lambda k: z[k])
            for a, b in zip(E, E[1:]):
                g = (wid[a[0]] + wid[b[0]]) / 2 - (z[b] - z[a])
                if g > 0: z[a] -= g * .3; z[b] += g * .3; worst = max(worst, g)
        for g in cab:
            if g in flat: z[g, 0] = z[g, 1] = (z[g, 0] + z[g, 1]) / 2; continue
            d = z[g, 1] - z[g, 0]; m = lg[g] - 60.
            if abs(d) > m: f = (abs(d) - m) / 2 * np.sign(d); z[g, 0] += f; z[g, 1] -= f
        if worst < .1: break
    out, sit, off, frames = {}, {}, {}, []
    for k, (g, cs) in enumerate(cab.items()):
        for j, c in enumerate(cs):
            u = j - (len(cs) - 1) / 2; pitch = 1.45; za, zb = z[g, 0], z[g, 1]; up = np.sign(zb - za) or 1.
            if g in flat: zm = (za + zb) / 2; Q = np.array([[side[g, 0] * Len[c] / 2, zm + u * pitch], [-side[g, 0] * Len[c] / 2, zm + u * pitch]])
            else: Q = path(Len[c], za + u * pitch, zb + u * pitch, side[g, 0], side[g, 1], ((k * 5) % 7 - 3) * 1.1 + u * .5)
            depth = ((k * 3) % 5 - 2) * 1.2; s = run(Q); off[c] = s[-1] - Len[c]; t0 = 0.
            for i, f in full[c]:
                V, N, C, n = W[i]; C = C[::-1] if f else C; l = run(C); m = len(C); t = t0 + l; t0 += l[-1]; idx = np.r_[np.repeat(np.arange(m), n), np.zeros(n + 1, int), np.full(n + 1, m - 1)]
                if f: idx = m - 1 - idx
                T0 = np.gradient(C, axis=0); T0 /= np.linalg.norm(T0, axis=1)[:, None]; pos = np.c_[np.interp(t, s, Q[:, 0]), np.full(m, depth), np.interp(t, s, Q[:, 1])]; T1 = np.gradient(pos, axis=0); T1 /= np.linalg.norm(T1, axis=1)[:, None]
                R = np.stack([turn(a, b) for a, b in zip(T0, T1)]); out[i] = (pos[idx] + np.einsum("nij,nj->ni", R[idx], V - C[idx]), np.einsum("nij,nj->ni", R[idx], N))
        for e, sl in ((0, 0), (1, -1)):                             # the frame at each end: plugs move with it
            o = np.mean([line[c][sl] for c in cs], 0); t = U(np.mean([U(line[c][sl] - line[c][3 if e == 0 else -4]) for c in cs], 0)); a = line[cs[-1]][sl] - line[cs[0]][sl] if len(cs) > 1 else np.cross(t, (0, 1., 0)) + 1e-6
            a = U(a - t * (a @ t)); F0 = np.stack([t, a, np.cross(t, a)], 1); X = [];
            for c in cs: i, f = full[c][0 if e == 0 else -1]; V1 = out[i][0]; n = W[i][3]; m = len(W[i][2]); k0 = (0 if e == 0 else m - 1); k0 = m - 1 - k0 if f else k0; X.append(V1[k0 * n:(k0 + 1) * n].mean(0))
            X = np.array(X); sx = np.sign(X[:, 0].mean()) or 1.; t1 = np.array([sx, 0, 0.]); a1 = np.array([0, 0, 1.]); F1 = np.stack([t1, a1, np.cross(t1, a1)], 1); M = np.eye(4); M[:3, :3] = F1 @ F0.T; M[:3, 3] = X.mean(0) - M[:3, :3] @ o; frames.append((o, M, g))
    keep = set()
    for i, (V, N, T, mat) in parts.items():
        if i in out: continue
        if KEEP.match(i) or WIRE.match(mat) and i not in W and i[-4:] not in ('plug',) and len(V) > 180 and rings(V): keep.add(i); continue
        if i.startswith(("trunk_right", "trunk_end")): v = V @ T[0][:3, :3].T + T[0][:3, 3]; out[i] = sleeve(v, N @ T[0][:3, :3].T); continue
        L = []
        for m in T:
            c = m[:3, :3] @ ((V.min(0) + V.max(0)) / 2) + m[:3, 3]; o, M, g = min(frames, key=lambda q: np.linalg.norm(q[0] - c))
            if np.linalg.norm(o - c) > 14 and not i.startswith('tie_'): L.append(None); continue      # sits on a wire that stays on the leg
            if i.startswith("tie_"): X = np.eye(4); X[:3, :3] = turn(m[:3, 2], np.array([0, 0, 1.])) @ m[:3, :3]; X[:3, 3] = (0, 0, m[2, 3]); L.append(X)
            else: L.append(M @ m)
        sit[i] = L
    return out, sit, keep, off
def sleeve(v, n):                                               # the braided sleeve, straightened on the trunk
    zs = np.linspace(v[:, 2].min(), v[:, 2].max(), 14); mid = np.array([v[np.argsort(abs(v[:, 2] - q))[:60]][:, :2].mean(0) for q in zs]); c = np.c_[np.interp(v[:, 2], zs, mid[:, 0]), np.interp(v[:, 2], zs, mid[:, 1])]; w = v.copy(); w[:, :2] -= c; return w, n
def turn(a, b):                                                 # the shortest rotation that brings direction a to b
    v = np.cross(a, b); c = float(a @ b)
    if c < -.99999: p = U(np.cross(a, (1., 0, 0) if abs(a[0]) < .9 else (0, 1., 0))); return 2 * np.outer(p, p) - np.eye(3)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]]); return np.eye(3) + K + K @ K / (1 + c)
def read(npz, js):
    z = np.load(npz); return {p["id"]: (z[p["id"] + ":v"].astype(float), z[p["id"] + ":n"].astype(float), [np.vstack([np.array(t, float).reshape(3, 4), [0, 0, 0, 1]]) for t in p["T"]], p["mat"]) for p in json.load(open(js))["parts"] if p["id"] + ":v" in z.files}
if __name__ == "__main__":
    R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); out, sit, keep, off = tree(read(os.path.join(os.environ.get("V2_OUT", os.path.expanduser("~/v2/out")), "loom.npz"), R + "/v2/out/loom.json"))
    v = np.concatenate([q[0] for q in out.values()]); w = max(off, key=lambda c: abs(off[c])); print(f"{len(out)} pieces laid flat, {sum(q is not None for L in sit.values() for q in L)} plugs, pins and ties on them, {len(keep)} kinds left on the leg; box {v.min(0).round()} to {v.max(0).round()} mm; length furthest off: {w} {off[w]:+.1f} mm")
