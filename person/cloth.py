"""THE CLOTHES: work shorts and a T-shirt, cut in the rest pose, then dropped on him by Blender's own cloth solver while he moves from the rest pose into the pose asked for.
The shorts are two flat grids (one for each leg, seam down the front and back middle, seam inside the leg), so every seam, hem, stitch and pocket has an exact place on the cloth: see trim.py."""
import os, sys, hashlib, json, numpy as np, bpy
from mathutils import Vector
from mathutils.bvhtree import BVHTree
import rig
MID = .0905                                                    # his middle, y
WAIST, HEM = 1.035, .742                                       # top of the waistband; hem of the shorts, high enough that the socket shows
N, UP, DOWN = 248, 80, 80                                       # columns round one leg; rows above and below the crotch
def body_shell(P, grow=0.):
    """what cloth falls on: his body without head and hands, and the socket"""
    import person
    nm = P.names; far = P.W[:, [i for i, b in enumerate(nm) if b.startswith(("head", "hand", "foot", "toes", "thumb", "index", "middle", "ring", "little"))]].sum(1) > .5; F = P.F[~far[P.F].all(1)]; stump = (P.W[:, nm.index("thigh.R")] > .5) & (P.V[:, 2] < .820 + rig.LIFT); F = F[~stump[F].all(1)]       # inside the socket no skin is met
    B = np.load(person.SRC + "brim.npz"); th = np.arange(B["r"].shape[1]) * 2 * np.pi / B["r"].shape[1]; rr = B["r"] + .0015; k = len(th); sv = np.stack([rr * np.cos(th), rr * np.sin(th), np.repeat(B["z"][:, None] + rig.LIFT, k, 1)], 2).reshape(-1, 3); q = np.arange(len(sv)).reshape(-1, k); a, b = q, np.roll(q, -1, 1); sf = np.stack([a[:-1], b[:-1], b[1:], a[1:]], -1).reshape(-1, 4); sw = np.zeros((len(sv), len(nm))); sw[:, nm.index("thigh.R")] = 1
    return np.r_[P.V, sv], np.r_[P.W, sw], np.r_[F, sf + len(P.V)]
def reach(tree, o, d, far=.4):                                   # how far the body goes from o along d (from outside in)
    d = Vector(d).normalized(); h = tree.ray_cast(Vector(o) + d * far, -d, far); return far - h[3] if h[0] is not None else 0.
def shorts_cut(P):
    V, W, F = body_shell(P); tree = BVHTree.FromPolygons([tuple(v) for v in V], [tuple(int(i) for i in f) for f in F]); mid = (np.abs(P.V[:, 1] - MID) < .003) & (P.W[:, P.names.index("thigh.R")] < .3) & (P.W[:, P.names.index("thigh.L")] < .5) & (P.V[:, 2] < .98) & (P.V[:, 2] > .7) & (np.abs(P.V[:, 0]) < .05); crotch = P.V[mid, 2].min() if mid.any() else .87; zc = crotch - .012
    print("crotch at %.3f" % crotch); grids = []; m = UP + DOWN
    for sg in (1, -1):
        G = np.zeros((m + 1, N + 1, 3)); ax = lambda z: (np.interp(z, [.5, .97], [.0, -.004]), np.interp(z, [.5, .97], [.181, .200])) if sg > 0 else (np.interp(z, [.5, .85, .97], [0, 0, -.004]), np.interp(z, [.5, .85, .97], [0, -.002, -.020]))
        for i in range(m + 1):
            if i < UP:
                t = i / UP; z = WAIST + (zc + .012 - WAIST) * t; a = np.linspace(0, np.pi, 160); ease = np.interp(z, [.90, .97, 1.0, WAIST], [.020, .014, .006, .0025])
                C = np.array([[0, MID, z]] * len(a)); D = np.c_[np.cos(a), sg * np.sin(a), 0 * a]; r = np.array([reach(tree, c, d) for c, d in zip(C, D)]); r = np.maximum(r, np.convolve(np.pad(r, 12, "reflect"), np.ones(25) / 25, "valid")) + ease; p = C + D * r[:, None]       # cloth bridges the hollows
                s = np.clip((t - .55) / .45, 0, 1); drop = np.sin(s * np.pi / 2); 
                for end, k in ((0, a), (-1, np.pi - a)): goal = np.array([p[end, 0] * np.cos(s * np.pi / 2) ** .8, MID, z - .004 * drop]); p = p + (goal - p[end]) * np.exp(-(k / .55) ** 2)[:, None]
            else:
                t = (i - UP) / DOWN; z = zc + (HEM - zc) * t; cx, cy = ax(z); a = np.linspace(0, 2 * np.pi, 220); D = np.c_[np.sin(a), -sg * np.cos(a), 0 * a]; C = np.array([[cx, cy, z]] * len(a))
                r = np.array([reach(tree, c, d, .16) for c, d in zip(C, D)]); r = np.maximum(r, np.convolve(np.r_[r[-21:-1], r, r[1:21]], np.ones(41) / 41, "valid")); inner = np.exp(-(np.minimum(a, 2 * np.pi - a) / .5) ** 2); lim = abs(cy - MID) - .002; ease = np.interp(t, [0, .3, 1], [.012, .018, .014 if sg > 0 else .027])      # about 64 cm round at both hems, as work shorts are: thigh 55.5, socket 46.7
                r = r + ease * (1 - .75 * inner * (1 - t)); inw = np.cos(a) > 0; r = np.where(inw, np.minimum(r, lim / np.maximum(np.cos(a), .05)), r); p = C + D * r[:, None]
            L = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]; u = np.linspace(0, L[-1], N + 1); G[i] = np.c_[[np.interp(u, L, p[:, k]) for k in range(3)]].T
        G[UP:, N] = G[UP:, 0]; grids.append(G)
    # one mesh: seams joined
    idx = np.zeros((2, m + 1, N + 1), int); pts = []
    for h, G in enumerate(grids):
        for i in range(m + 1):
            for j in range(N + 1):
                if h == 1 and i <= UP and j in (0, N): idx[h, i, j] = idx[0, i, j]; continue
                if i >= UP and j == N: idx[h, i, j] = idx[h, i, 0]; continue
                idx[h, i, j] = len(pts); pts.append(G[i, j])
    X = np.array(pts); F = []
    for h in (0, 1):
        q = idx[h]; f = np.stack([q[:-1, :-1], q[1:, :-1], q[1:, 1:], q[:-1, 1:]], -1).reshape(-1, 4); F.append(f if h == 0 else f[:, ::-1])
    F = np.concatenate(F); pin = np.unique(idx[:, :3].ravel())
    nb = neighbours(F, len(X)); free = np.ones(len(X), bool); free[pin] = False; free[idx[:, -1].ravel()] = False
    for _ in range(12): X[free] += .5 * (nb @ X - X)[free]; X = push(tree, X, .004, free)
    return X, F, idx, pin
def shorts_faces(idx, X):
    """faces, and for each corner its place on the cloth: u to the front or back of the side seam, v down from the top edge, metres; the right half lies above the left one in the picture"""
    F, U = [], []; m, n = idx.shape[1] - 1, idx.shape[2] - 1
    for h in (0, 1):
        q = idx[h]; P = X[q]; L = np.r_["1", np.zeros((m + 1, 1)), np.cumsum(np.linalg.norm(np.diff(P, axis=1), axis=2), 1)]; u = L - L[:, n // 2:n // 2 + 1]; v = np.r_["0", np.zeros((1, n + 1)), np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=2), 0)]; v = v * .25 + .75 * v.mean(1, keepdims=True); uv = np.stack([u, v], -1); c = lambda A: np.stack([A[:-1, :-1], A[1:, :-1], A[1:, 1:], A[:-1, 1:]], -2 if A.ndim == 3 else -1).reshape((-1, 4) + A.shape[2:])
        f, g = c(q), c(uv); f, g = (f, g) if h == 0 else (f[:, ::-1], g[:, ::-1]); F.append(f); U.append(np.stack([(g[..., 0] + SHEET / 2) / SHEET, 1 - (g[..., 1] + h * SHEET / 2 + .005) / SHEET], -1))
    return np.concatenate(F), np.concatenate(U), None
SHEET = .90                                                    # the picture of the cloth is .9 m square
class neighbours:
    """the mean of the points next to each point (Blender's Python has no scipy)"""
    def __init__(s, F, n):
        i = np.concatenate([F[:, k] for k in range(4)] * 2); j = np.concatenate([F[:, (k + 1) % 4] for k in range(4)] + [F[:, (k - 1) % 4] for k in range(4)]); e = np.unique(i * n + j); s.i, s.j, s.n = e // n, e % n, n; s.c = np.bincount(s.i, minlength=n)[:, None]
    def __matmul__(s, X): return np.stack([np.bincount(s.i, X[s.j, k], s.n) for k in range(X.shape[1])], 1) / np.maximum(s.c, 1)
def push(tree, X, gap, free):
    for i in np.where(free)[0]:
        h = tree.find_nearest(Vector(X[i]), .05)
        if h[0] is None: continue
        d = Vector(X[i]) - h[0]; s = d.dot(h[1])
        if s < gap: X[i] = np.array(h[0] + h[1] * gap)
    return X
def weights_near(P, X, W, V, k=6):
    """weights for cloth: a smooth mean of the nearest points of the body"""
    from mathutils.kdtree import KDTree
    t = KDTree(len(V)); [t.insert(v, i) for i, v in enumerate(V)]; t.balance(); q = [t.find_n(x, k) for x in X]; d = np.array([[a[2] for a in r] for r in q]); i = np.array([[a[1] for a in r] for r in q]); w = 1 / (d + .008) ** 2; w /= w.sum(1, keepdims=True); return np.einsum("ij,ijk->ik", w, W[i])
def near_weights(V, X, W):
    """weights of the nearest points of a cloth, for what is sewn on it"""
    from mathutils.kdtree import KDTree
    t = KDTree(len(X)); [t.insert(x, i) for i, x in enumerate(X)]; t.balance(); return W[[t.find(v)[1] for v in V]].astype("f8")
CLOTH = dict(shorts=dict(stretch=2e9, shear=6e6, bend=1.6e6, gap=.0025, mu=.35, self=.0024, sub=60, settle=6, move=26, hold=26), shirt=dict(stretch=8e8, shear=3e5, bend=1.1e4, gap=.0030, mu=.50, self=.0030, sub=50, settle=6, move=26, hold=26))
def undo(P, X, W, M):
    """where points of the pose M would lie in the rest pose, each moved rigidly by its own weights"""
    import person
    o = person.skin(np.zeros_like(X), W, M); R = np.stack([person.skin(np.tile(e, (len(X), 1)), W, M) - o for e in np.eye(3)], 2); return np.einsum("ikj,ik->ij", R, X - o)
def into(a, f):
    """part f of the way from the pose the garments are cut on, arms spread, into the angles a. The arms come down from outside: at zero degrees they would hang inside the hips"""
    return {k: v * f for k, v in a.items()} | {k: a.get(k, 0.) * f + 28 * (1 - f) for k in ("shoulder_out_L", "shoulder_out_R")}
def simulate(P, name, X, F, W, pin, shells, angles, **more):
    """X: cloth in the rest pose. pin: 0 to 1, how firmly a point is held to the body. shells: [(points, weights, faces)] it falls on. Gives back the cloth in that pose, without the shift to the ground, and the pose."""
    import person, subprocess, tempfile
    K = 9; path = []; A = angles
    for q in range(K): f = q / (K - 1); f = f * f * (3 - 2 * f); path.append(into({k: v for k, v in A.items() if k not in ("stand", "root")}, f))
    arms_clear(P, path, 1, shells[0])
    Ms = [np.stack([rig.solve(a, P.H, P.C)[b] for b in P.names]) for a in path]; pts, tri, n = [], [], 0
    for V, Wb, Fb in shells: pts.append([person.skin(V, Wb, M) for M in Ms]); tri += [Fb[:, [0, 1, 2]] + n, Fb[:, [0, 2, 3]] + n]; n += len(V)
    job = dict(X=X, F=F, shell=np.concatenate(pts, 1), shell_T=np.concatenate(tri), pin=pin, pin_at=np.stack([person.skin(X, W, M) for M in Ms])); job |= {"p_" + k: v for k, v in (CLOTH[name] | {k: v for k, v in more.items() if np.isscalar(v)}).items()}; job |= {k: v for k, v in more.items() if not np.isscalar(v)}
    with tempfile.TemporaryDirectory(dir=person.OUT) as d:
        np.savez(d + "/job.npz", **job); env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}; subprocess.run([os.environ.get("PERSON_PYTHON", "python"), os.path.join(os.path.dirname(os.path.abspath(__file__)), "fall.py"), d + "/job.npz", d + "/out.npz"], check=True, env=env); out = np.load(d + "/out.npz")["X"]
    return out, Ms[-1]
def quads(F):
    """each face cut into four: the new faces, and a function that carries any values of the points along"""
    n = F.max() + 1; e = np.sort(np.concatenate([F[:, [k, (k + 1) % 4]] for k in range(4)]), 1); u, inv = np.unique(e, axis=0, return_inverse=True); E = n + inv.ravel().reshape(4, -1); c = n + len(u) + np.arange(len(F)); return np.concatenate([np.stack([F[:, k], E[k], c, E[(k - 1) % 4]], 1) for k in range(4)]), lambda A: np.concatenate([A, A[u].mean(1), A[F].mean(1)])
def cornerquads(U): c = U.mean(1); m = [(U[:, k] + U[:, (k + 1) % 4]) / 2 for k in range(4)]; return np.concatenate([np.stack([U[:, k], m[k], c, m[(k - 1) % 4]], 1) for k in range(4)])
def rims(F):
    """open edges of a mesh, as closed rows of points"""
    e = np.concatenate([F[:, [k, (k + 1) % 4]] for k in range(4)]); u, i, c = np.unique(np.sort(e, 1), axis=0, return_index=True, return_counts=True); nx = {int(a): int(b) for a, b in e[i[c == 1]]}; out = []
    while nx:
        a = next(iter(nx)); r = [a]; b = nx.pop(a)
        while b in nx: r.append(b); b = nx.pop(b)
        out.append(r)
    return out
def vertex_normals(V, F): n = np.cross(V[F[:, 2]] - V[F[:, 0]], V[F[:, 3]] - V[F[:, 1]]); N = np.stack([sum(np.bincount(F[:, k], n[:, j], len(V)) for k in range(4)) for j in range(3)], 1); return N / (np.linalg.norm(N, axis=1, keepdims=True) + 1e-12)
def relax(X, F):
    """rounds off the corners that cutting faces in four leaves"""
    nb = neighbours(F, len(X)); e = np.concatenate([F[:, [k, (k + 1) % 4]] for k in range(4)]); u, c = np.unique(np.sort(e, 1), axis=0, return_counts=True); free = np.ones(len(X), bool); free[u[c == 1].ravel()] = False
    for _ in range(4): X = X.copy(); X[free] += .5 * (nb @ X - X)[free]
    return X
def shirt_cut(P):
    """MakeHuman's T-shirt (CC0), its faces cut in four, let out until it hangs as cotton does, longer below"""
    Z = P.Z; F = Z["shirt_F"].astype(int); X = Z["shirt_V"].astype("f8"); W = Z["shirt_W"].astype("f8"); T = Z["shirt_T"].astype("f8"); print("shirt: %d faces, z %.3f to %.3f" % (len(F), X[:, 2].min(), X[:, 2].max())); G, c = quads(F); X, W = c(X), c(W); TT = cornerquads(T[Z["shirt_U"].astype(int)]); G, c = quads(G); X, W = c(X), c(W); TT = cornerquads(TT); X = relax(X, G); nb = neighbours(G, len(X)); N = vertex_normals(X, G)
    R = [r for r in rims(G) if len(r) > 40]; z = [X[r, 2].mean() for r in R]; hem = R[int(np.argmin(z))]; neck = R[int(np.argmax(z))]; sl = [r for r in R if r is not hem and r is not neck]
    for _ in range(12): N = nb @ N
    arm = W[:, [P.names.index(b + s) for b in ("upperarm", "forearm") for s in (".L", ".R")]].sum(1); 
    body = arm < .25; cx = .5 * (X[hem, 0].min() + X[hem, 0].max()); an = np.arctan2(X[:, 1] - MID, X[:, 0] - cx); rad = np.hypot(X[:, 0] - cx, X[:, 1] - MID); bins = np.linspace(-np.pi, np.pi, 49); ch = body & (X[:, 2] > 1.20) & (X[:, 2] < 1.36)       # cotton hangs from the chest and the shoulder blades and falls free below: nowhere narrower than up there
    R = np.array([rad[ch & (np.abs(np.angle(np.exp(1j * (an - b)))) < .16)].max(initial=0.) for b in bins[:-1]]); R = np.where(R > 0, R, np.median(R[R > 0])); R = np.convolve(np.r_[R[-3:], R, R[:3]], np.ones(7) / 7, "valid"); want = np.interp(an, bins, np.r_[R, R[0]]) + .004; low = np.clip((1.27 - X[:, 2]) / .10, 0, 1); low = low * low * (3 - 2 * low); gro = np.where(body, 1 + .2 * low * np.maximum(0, want / rad - 1), 1.); X[:, 0] = cx + (X[:, 0] - cx) * gro; X[:, 1] = MID + (X[:, 1] - MID) * gro
    X = relax(X, G)
    for r, k in ((neck, 3), (sl[0], 2), (sl[1], 2)):            # even rims: only the slow waves of each edge stay, and the cloth beside it goes along
        Y = X[r]; f = np.fft.rfft(Y, axis=0); f[k + 1:] = 0; d = np.zeros_like(X); d[r] = np.fft.irfft(f, len(r), axis=0) - Y; w = np.zeros(len(X), bool); w[r] = True; tot = d.copy()
        for _ in range(16): d = nb @ d; d[w] = tot[w]
        X = X + d
    for _ in range(4): X[neck] += .5 * ((X[np.roll(neck, 1)] + X[np.roll(neck, -1)]) / 2 - X[neck])                  # an even neckline
    ed = edge_distance(X, G, [hem, neck] + sl); soft = np.clip((ed - .012) / .03, 0, 1)[:, None] * np.clip((.5 - arm) / .3, 0, 1)[:, None]
    for _ in range(40): X = X + .5 * soft * (nb @ X - X)          # MakeHuman's shirt has a sharp crease round each shoulder blade and breast, 120 mm from the middle and at 1.11 m, which showed as a fine line where no seam is
    bd = (arm < .25) & (X[:, 2] < 1.12); an = np.arctan2(X[:, 1] - MID, X[:, 0] - cx); rad = np.hypot(X[:, 0] - cx, X[:, 1] - MID); ring = (arm < .25) & (np.abs(X[:, 2] - 1.12) < .02); R = np.array([rad[ring & (np.abs(np.angle(np.exp(1j * (an - b)))) < .12)].mean() for b in bins[:-1]]); R = np.convolve(np.r_[R[-2:], R, R[:2]], np.ones(5) / 5, "valid"); own = P.W[:, [i for i, b in enumerate(P.names) if b.startswith(("upperarm", "forearm", "hand", "clavicle") + rig.FING)]].sum(1) < .1; Q = P.V[own & (P.V[:, 2] > .90) & (P.V[:, 2] < 1.04)]; qa, qr = np.arctan2(Q[:, 1] - MID, Q[:, 0] - cx), np.hypot(Q[:, 0] - cx, Q[:, 1] - MID); seat = np.array([qr[np.abs(np.angle(np.exp(1j * (qa - b)))) < .12].max() for b in bins[:-1]]) + .022; want = np.maximum(np.interp(an, bins, np.r_[R, R[0]]) * (1 + .25 * (1.12 - X[:, 2])), np.interp(an, bins, np.r_[seat, seat[0]]) * np.clip((1.12 - X[:, 2]) / .10, 0, 1));      # and room for the seat, or the hem lies on top of it and bunches
    f = np.clip((1.12 - X[:, 2]) / .06, 0, 1); k = np.where(bd, 1 + f * (want / rad - 1), 1.); X[:, 0] = cx + (X[:, 0] - cx) * k; X[:, 1] = MID + (X[:, 1] - MID) * k      # straight down from the waist to the hem, a touch wider below: no hem that draws in
    up = np.clip((X[:, 2] - 1.36) / .12, 0, 1) * (1 - arm); X = X + N * (.0095 * (1 - .8 * up) * (1 + .1 * arm))[:, None]; back = .5 - .5 * np.cos(np.arctan2(X[:, 1] - MID, X[:, 0] - cx)); X[:, 2] -= np.clip((1.12 - X[:, 2]) / .15, 0, 1) * (X[hem, 2].mean() - .965) + np.clip((1.24 - X[:, 2]) / .26, 0, 1) * (arm < .25) * .055 * back      # longer behind: the back rides up when he leans
    for s in (".L", ".R"):                                      # the sleeve comes closer to the arm towards its hem
        a, b = P.H["upperarm" + s], P.H["forearm" + s]; d = (b - a) / np.linalg.norm(b - a); t = (X - a) @ d; k = W[:, [P.names.index(q + s) for q in ("upperarm", "forearm")]].sum(1); q = a + t[:, None] * d; X = q + (X - q) * (1 - .13 * np.clip(k, 0, 1) * np.clip((t - .03) / .12, 0, 1))[:, None]
    for _ in range(300): W[neck] = (W[np.roll(neck, 1)] + 2 * W[neck] + W[np.roll(neck, -1)]) / 4                        # and it moves as one
    return X, G, W, TT, hem, neck, sl
def edge_distance(X, G, rows):
    d = np.full(len(X), 9.)
    for r in rows: d[r] = 0
    e = np.unique(np.sort(np.concatenate([G[:, [k, (k + 1) % 4]] for k in range(4)] + [G[:, [0, 2]], G[:, [1, 3]]]), 1), axis=0); L = np.linalg.norm(X[e[:, 0]] - X[e[:, 1]], axis=1)
    for _ in range(24): np.minimum.at(d, e[:, 0], d[e[:, 1]] + L); np.minimum.at(d, e[:, 1], d[e[:, 0]] + L)
    return d
def sewing(P, X, G, W, rows, edge):
    """lines for the needle on the shirt: how far along its open edge each point near one lies; and the distance from the seam round the arm and over the shoulder (9 where there is none)"""
    from mathutils.kdtree import KDTree
    along = np.zeros(len(X)); near = np.where(edge < .06)[0]; pts, at = [], []
    for r in rows: L = np.r_[0, np.cumsum(np.linalg.norm(np.diff(X[r], axis=0), axis=1))]; pts += list(X[r]); at += list(L)
    t = KDTree(len(pts)); [t.insert(p, i) for i, p in enumerate(pts)]; t.balance(); along[near] = [at[t.find(X[i])[1]] for i in near]; arm = np.full(len(X), -9.); N = vertex_normals(X, G)       # far away the numbers are large but keep their side, or a seam would show where they change
    for s, sg in ((".L", 1), (".R", -1)): a, b = P.H["upperarm" + s], P.H["forearm" + s]; d = np.array([0, sg * .985, -.17]); q = (X - a - d * .006) @ d; far = (W[:, [P.names.index(b + s) for b in ("upperarm", "forearm")]].sum(1) > .3) & (q > 0); arm[far] = 9.; m = (np.abs(q) < .04) & (X[:, 2] > a[2] - .125) & (np.abs(X[:, 0] - a[0]) < .13); arm[m] = q[m]                    # the armhole: nearly upright, from the shoulder point down to the armpit
    top = np.where(X[:, 0] > P.H["upperarm.L"][0] + .004, 9., -9.); m = (N[:, 2] > .35) & (X[:, 2] > P.H["upperarm.L"][2] - .01) & (np.abs(X[:, 0] - P.H["upperarm.L"][0]) < .05) & (arm < 0); top[m] = (X[:, 0] - P.H["upperarm.L"][0] - .004)[m]; return along, arm, top
def neckline(D, body):
    """the edge at the neck is held to the bones, and the skin bulges past it when he leans: lifts the cloth round the neck clear of the skin and gives its edge an even run"""
    X, G, r = D["shirt"].copy(), D["shirt_F"], D["shirt_neck"]; e = edge_distance(X, G, [r]); near = np.where(e < .07)[0]; fade = np.clip((.07 - e) / .03, 0, 1)[:, None]; nb = neighbours(G, len(X))
    def lift(X, gap):
        d = np.zeros_like(X)
        for i in near:
            h = body.find_nearest(Vector(X[i]), .06)
            if h[0] is not None: d[i] = np.array(h[1]) * max(0., gap - (Vector(X[i]) - h[0]).dot(h[1]))
        top = np.linalg.norm(d, axis=1)
        for _ in range(6): m = nb @ d; w = np.linalg.norm(m, axis=1) > top; d[w] = m[w]; top = np.maximum(top, np.linalg.norm(d, axis=1) * .9)
        return X + d * fade
    X = lift(X, .0035); Y = X[r]; f = np.fft.rfft(Y, axis=0); f[5:] = 0; d = np.zeros_like(X); d[r] = np.fft.irfft(f, len(r), axis=0) - Y; on = np.zeros(len(X), bool); on[r] = True; tot = d.copy()
    for _ in range(14): d = nb @ d; d[on] = tot[on]
    return D | dict(shirt=lift(X + d * fade, .0030))
def collar(D, body=None):
    """a ribbed band round the neck of the shirt"""
    X, G, r = D["shirt"], D["shirt_F"], D["shirt_neck"]; P = X[r]; k = len(r); c = P.mean(0); N = vertex_normals(X, G)[r] if body is None else np.array([body.find_nearest(Vector(p))[1] for p in P]); t = np.roll(P, -1, 0) - np.roll(P, 1, 0); t /= np.linalg.norm(t, axis=1, keepdims=True); inw = np.cross(N, t); inw *= np.sign(((c + [0, 0, .06] - P) * inw).sum(1, keepdims=True))      # it stands up along the neck
    for _ in range(12): P = (np.roll(P, 1, 0) + 2 * P + np.roll(P, -1, 0)) / 4
    for _ in range(16): inw, N = [(np.roll(a, 1, 0) + 2 * a + np.roll(a, -1, 0)) / 4 for a in (inw, N)]
    prof = [(-.004, .0006), (-.001, .0016), (.005, .0022), (.012, .0020), (.017, .0012), (.0185, -.0002), (.016, -.0012), (.006, -.0010)]; rows = []
    for a, b in prof:
        S = P + inw * a
        if body is not None and a > 0:                           # the band lies on his neck, it does not cut into it
            for i in range(k):
                h = body.find_nearest(Vector(S[i]), .05)
                if h[0] is not None: d = (Vector(S[i]) - h[0]).dot(h[1]); S[i] += np.array(h[1]) * max(0., .0022 - d)
            for _ in range(3): S = (np.roll(S, 1, 0) + 2 * S + np.roll(S, -1, 0)) / 4
        rows.append(S + N * b)
    V = np.concatenate(rows); m = len(prof); F = np.array([[i * k + j, i * k + (j + 1) % k, (i + 1) * k + (j + 1) % k, (i + 1) * k + j] for i in range(m - 1) for j in range(k)]); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(np.r_[P, P[:1]], axis=0), axis=1))] / 1.9
    U = np.array([[[s[j], prof[i][0]], [s[j + 1], prof[i][0]], [s[j + 1], prof[i + 1][0]], [s[j], prof[i + 1][0]]] for i in range(m - 1) for j in range(k)]); flip = (np.cross(V[F[0, 1]] - V[F[0, 0]], V[F[0, 3]] - V[F[0, 0]]) @ N[0]) < 0; return V, (F[:, ::-1] if flip else F), (U[:, ::-1] if flip else U)
PW, PH, PF = .165, .150, .055                                  # the pocket on the thigh: wide, high, flap
def pocket(D, h, nu=46, nv=60):
    """-> points, faces, places on the pocket's sheet. It is sewn on along three sides and follows the cloth under it; the flap lies over its mouth"""
    idx = D["shorts_idx"][h]; X = D["shorts"][idx]; C = D["shorts_cut"][idx]; m, n = idx.shape[0] - 1, idx.shape[1] - 1; L = np.c_[np.zeros(m + 1), np.cumsum(np.linalg.norm(np.diff(C, axis=1), axis=2), 1)]; c = n // 2; L -= L[:, c:c + 1]; v = np.r_[0, np.cumsum(np.linalg.norm(np.diff(C[:, c], axis=0), axis=1))]
    nr = np.cross(np.roll(X, -1, 1) - np.roll(X, 1, 1), np.r_[X[1:], X[-1:]] - np.r_[X[:1], X[:-1]]); nr[:, 0], nr[:, -1] = nr[:, 1], nr[:, -2]; nr /= np.linalg.norm(nr, axis=2, keepdims=True) + 1e-12
    if ((X[UP:, c] - X[UP:].mean(1)) * nr[UP:, c]).sum() < 0: nr = -nr
    for _ in range(3): nr[1:-1, 1:-1] = (nr[1:-1, 1:-1] * 2 + nr[:-2, 1:-1] + nr[2:, 1:-1] + nr[1:-1, :-2] + nr[1:-1, 2:]) / 6
    nr /= np.linalg.norm(nr, axis=2, keepdims=True) + 1e-12
    def at(A, uu, vv):
        i = np.interp(vv, v, np.arange(m + 1)); i0 = np.clip(i.astype(int), 0, m - 1); f = i - i0; J = np.arange(n + 1.); j = np.array([np.interp(q, L[k], J) * (1 - g) + np.interp(q, L[k + 1], J) * g for q, k, g in zip(uu, i0, f)]); j0 = np.clip(j.astype(int), 0, n - 1); g = j - j0; return ((1 - f) * (1 - g))[:, None] * A[i0, j0] + (f * (1 - g))[:, None] * A[i0 + 1, j0] + ((1 - f) * g)[:, None] * A[i0, j0 + 1] + (f * g)[:, None] * A[i0 + 1, j0 + 1]
    top = v[-1] - .042 - PH; ph = np.random.default_rng(40 + h).uniform(0, 6.28, 9); Vs, Fs, Us, k = [], [], [], 0
    for part, H, rows in (("pocket", PH, nv), ("flap", PF, 26)):
        A, B = np.meshgrid(np.linspace(0, 1, nu), np.linspace(0, 1, rows)); e = np.minimum(A, 1 - A) * PW; q = 1 - np.exp(-np.minimum(e, (1 - B) * H) / .0045)
        wav = np.sin(7 * A + 4 * B + ph[0]) + np.sin(4 * A - 8 * B + ph[1]) + .6 * np.sin(13 * B + 5 * A + ph[2])
        if part == "pocket": lift = .0007 + q * (.0011 + .0022 * B ** 2 + .00045 * wav); vv = top + B * H; S0 = PF             # washed flat: it lies on the leg and bags a little below
        else: lift = .0016 + np.clip(B / .15, 0, 1) * (.0016 + .0008 * q) + .0014 * B ** 3 * (1 + .5 * np.sin(5 * A + ph[3])) + .0003 * wav * B; vv = top - .012 + B * H + .0022 * B * np.sin(3.1 * A) ** 2; S0 = 0.
        u = ((A - .5) * PW + .004).ravel(); vv = vv.ravel(); o, w = at(X, u, vv), at(nr, u, vv); w /= np.linalg.norm(w, axis=1, keepdims=True); r, t = A.shape; ids = np.arange(r * t).reshape(r, t); f = np.stack([ids[:-1, :-1], ids[1:, :-1], ids[1:, 1:], ids[:-1, 1:]], -1).reshape(-1, 4); uv = np.stack([A, 1 - (S0 + B * H) / (PH + PF)], -1).reshape(-1, 2)[f]
        P3 = o + w * lift.ravel()[:, None]; g = f[len(f) // 2]
        if np.cross(P3[g[1]] - P3[g[0]], P3[g[3]] - P3[g[0]]) @ w[g[0]] < 0: f, uv = f[:, ::-1], uv[:, ::-1]
        Vs.append(P3); Fs.append(f + k); Us.append(uv); k += r * t
    return np.concatenate(Vs), np.concatenate(Fs), np.concatenate(Us)
def hemmed(D):
    """the hem is two layers and a row of stitches: it bends round, never to a point. The solver's hem is one cloth and folds like paper; so what is tighter than about 2 cm is smoothed along the hem, fading out 5 cm above it"""
    X = D["shorts"].astype("f8").copy(); C = D["shorts_cut"]; ix = D["shorts_idx"]
    for h in (0, 1):
        q = ix[h]; c = q.shape[1] // 2; v = np.r_[0, np.cumsum(np.linalg.norm(np.diff(C[q[:, c]], axis=0), axis=1))]; r = np.where(v[-1] - v < .055)[0]; G = X[q[r]][:, :-1]; w = np.clip((.055 - (v[-1] - v[r])) / .030, 0, 1); w = (w * w * (3 - 2 * w))[:, None, None]; S = G.copy()
        for k in range(130): S = S + (.33 if k % 2 == 0 else -.336) * 1.5 * ((np.roll(S, 1, 1) + np.roll(S, -1, 1)) / 2 - S) if k < 60 else (np.roll(S, 1, 1) + 2 * S + np.roll(S, -1, 1)) / 4 if k < 100 else S
        G = (1 - w) * G + w * S; X[q[r][:, :-1]] = G
    return X
def net(shape, step, seed, high=.0030):
    """crumpled cotton: rounded ridges up to about 5 mm high where they cross, 6 to 9 cm long, in three directions, between flat dents; here more, there less. The solver's cloth is too soft to keep it: drawn by hand after photographs of cargo shorts -> metres out from the cloth"""
    import relief; g = lambda cell, sd: relief.noise(shape, np.array(cell) / step, np.random.default_rng(sd), 1); y, x = np.mgrid[:shape[0], :shape[1]] * step; out = np.zeros(shape); more = np.clip(.55 + .8 * g((.07, .09), seed + 200), .08, 1.2)
    for k, (turn, long, wide, part) in enumerate(((.5, .085, .020, 1.), (-.7, .070, .017, .85), (1.35, .060, .015, .6))):      # three directions in which it was pressed, the net is where they cross
        c, z = np.cos(turn), np.sin(turn); bent = .010 * g((.05, .05), seed + 300 + k); u, v = c * x + z * y, -z * x + c * y + bent
        rg = np.random.default_rng(seed + 10 * k); n = int(np.ptp(u) / long) + 3, int(np.ptp(v) / wide) + 3; a = rg.normal(size=(n[1], n[0])); fu, fv = (u - u.min()) / long, (v - v.min()) / wide; iu, iv = np.clip(fu.astype(int), 0, n[0] - 2), np.clip(fv.astype(int), 0, n[1] - 2); t, w = fu - iu, np.clip(fv - iv, 0, 1); t, w = t * t * (3 - 2 * t), w * w * (3 - 2 * w)
        f = (a[iv, iu] * (1 - t) + a[iv, iu + 1] * t) * (1 - w) + (a[iv + 1, iu] * (1 - t) + a[iv + 1, iu + 1] * t) * w; d = np.abs(f) / np.hypot(np.hypot(*np.gradient(f, step)), 45.); out += part * np.exp(-(d / .0058) ** 1.7) * np.clip(.5 + .9 * g((.045, .045), seed + 400 + k), 0, 1.2)
    return high * more * (out - .40)
def creased(D):
    """the shorts as they are drawn: the sharp small creases that sitting and walking press into cotton, which the solver's cloth is too coarse and too soft to keep: a fan from the crotch over the front, short ones across the back of the thigh. By hand after photographs, not solved -> places of all points"""
    X = hemmed(D); C = D["shorts_cut"]; ix = D["shorts_idx"]; zc = C[np.intersect1d(ix[0], ix[1]), 2].min(); out = np.zeros(len(X)); N = np.zeros_like(X); cnt = np.zeros(len(X))
    for h in (0, 1):
        rg = np.random.default_rng(90 + h); q = ix[h]; P, S = X[q], C[q]; r0 = int(np.argmin(np.abs(S[:, 0, 2] - zc))); L = np.c_[np.zeros(len(q)), np.cumsum(np.linalg.norm(np.diff(S, axis=1), axis=2), 1)]; v = np.r_[0, np.cumsum(np.linalg.norm(np.diff(S[:, S.shape[1] // 2], axis=0), axis=1))]; v = np.repeat((v - v[r0])[:, None], q.shape[1], 1)
        n = np.cross(np.gradient(P, axis=1), np.gradient(P, axis=0)); n /= np.linalg.norm(n, axis=2, keepdims=True) + 1e-12; m = P[r0 + 8:]; n = n if ((m - m.mean(1, keepdims=True)) * n[r0 + 8:]).sum() > 0 else -n
        w = np.zeros(q.shape)
        for end in (0, 1):
            u = L if end == 0 else L[:, -1:] - L; k = 12; front = S[r0 + 10, k if end == 0 else -k, 0] > S[r0 + 10].mean(0)[0]
            F = ((.012, -.012, -34, .105, .0042, .0026), (.010, .004, -17, .130, .0046, .0030), (.014, .016, -3, .115, .0044, .0028), (.012, .034, 11, .090, .0040, .0022), (.034, .052, 20, .070, .0040, .0018), (.020, .022, -24, .200, .0085, .0034), (.030, .050, -10, .190, .0080, .0032), (.060, .078, -16, .150, .0075, .0026)) if front else ((.020, .010, 6, .120, .0050, .0026), (.034, .030, -5, .130, .0046, .0028), (.018, .050, 4, .100, .0044, .0024), (.050, .068, -8, .080, .0042, .0018), (.040, .018, 9, .210, .0080, .0036), (.050, .044, -4, .220, .0075, .0034), (.080, .066, 7, .170, .0070, .0028))
            for u0, v0, ang, l, wd, hh in F:
                t = np.radians(ang + rg.normal(0, 5)); l = l * rg.uniform(.8, 1.2); a, b = (u - u0) * np.cos(t) + (v - v0) * np.sin(t), -(u - u0) * np.sin(t) + (v - v0) * np.cos(t); b = b - rg.uniform(-1.3, 1.3) * a * (a - l) - .0012 * np.sin(a / .013 + rg.uniform(0, 6)); r = np.clip(a / l, 0, 1); g = wd * (.8 + .7 * r); w += 2.4 * hh * np.sin(np.pi * r ** .7) * (np.exp(-np.abs(b / g) ** 1.6) - .5 * np.exp(-((b - 1.8 * g) / (1.2 * g)) ** 2))
        import relief; g = lambda cell, sd: relief.noise(q.shape, np.array(cell) / .0027, np.random.default_rng(sd), 2); w = np.maximum(w, -.0010) + .0054 * (.42 - np.sqrt(g((.042, .085), 30 + h) ** 2 + .004)) * np.clip(.6 + .7 * g((.12, .12), 40 + h), .2, 1.3)       # and the large soft dents of a worn pair, everywhere
        w += net(q.shape, .0027, 50 + h); w = np.maximum(w, -.0032)
        w = w * np.clip((v[-1:] - v) / .035 - .3, 0, 1) * np.clip((v - v[0]) / .06, 0, 1); np.add.at(out, q, w); np.add.at(N, q, n); np.add.at(cnt, q, 1)
    return (X + N / (np.linalg.norm(N, axis=1, keepdims=True) + 1e-12) * (out / np.maximum(cnt, 1))[:, None]).astype("f4")
def worn(rows, cols, H, h):
    """creases of a used pocket, metres out from the cloth: slanting from the upper corners, one across the lower third, a bag at the bottom and the pucker along the stitches. Drawn by hand after photographs of cargo shorts, not solved"""
    A, B = np.meshgrid(np.linspace(0, 1, cols), np.linspace(0, 1, rows)); x, y = (A - .5) * PW, B * H; e = np.minimum(A, 1 - A) * PW; g = H - y; ph = np.random.default_rng(70 + h).uniform(0, 6.28, 8)
    out = .0040 * np.sin(np.pi * B ** 1.7) * (1 - np.exp(-e / .012))
    for x0, y0, ang, l, wd, hh, bend in ((-.068, .030, 38, .085, .0060, .0028, .9), (.066, .046, 146, .070, .0055, .0024, -1.1), (-.030, .108, 8, .080, .0065, .0026, 1.3), (.050, .094, 118, .040, .0055, .0018, .6)):
        t = np.radians(ang + 8 * np.sin(ph[0] + 9 * x0)); a, b = (x - x0) * np.cos(t) + (y - y0) * np.sin(t), -(x - x0) * np.sin(t) + (y - y0) * np.cos(t); b = b - bend * a * (a - l); w = wd * (1 + .5 * np.clip(a / l, 0, 1)); out += 1.5 * hh * np.sin(np.pi * np.clip(a / l, 0, 1)) ** .8 * (np.exp(-(b / w) ** 2) - .55 * np.exp(-((b - 1.7 * w) / (1.2 * w)) ** 2))
    out += net(out.shape, PW / (cols - 1), 70 + h, .0026) * (1 - np.exp(-e / .010)) * np.clip(g / .012, 0, 1)
    return np.maximum(out + .0008 * np.exp(-e / .009) * np.sin(y / .0024 + 2 * np.sin(y / .017 + ph[1])) + .0008 * np.exp(-g / .009) * np.sin(x / .0025 + 2 * np.sin(x / .019 + ph[2])), -.0004)
def sewn(D, h):
    """the pocket as it is drawn: a sewn edge of four layers bends softly where the single cloth under it makes a sharp fold. Smoothed along both edges, then lifted clear of the cloth again"""
    import wear
    V, F, U = pocket(D, h); T = wear.tree(D["shorts"], D["shorts_F"]); a = 0
    for rows, gap in ((60, .0011), (26, .0026)):
        G = V[a:a + rows * 46].reshape(rows, 46, 3).copy(); G0 = G.copy()
        for _ in range(60):
            Q = G.copy(); Q[1:-1] = (G[:-2] + 2 * G[1:-1] + G[2:]) / 4; G = Q; Q = G.copy(); Q[:, 1:-1] = (G[:, :-2] + 6 * G[:, 1:-1] + G[:, 2:]) / 8; G = Q
        q, m = zip(*[T.find_nearest(Vector(p))[:2] for p in G0.reshape(-1, 3)]); sg = np.sign(((G0.reshape(-1, 3) - np.array(q)) * np.array(m)).sum(1).mean())
        for _ in range(4):                                      # the edge is lifted as a whole, not point by point
            p, n = zip(*[T.find_nearest(Vector(x))[:2] for x in G.reshape(-1, 3)]); n = sg * np.array(n); up = np.maximum(0, gap - ((G.reshape(-1, 3) - np.array(p)) * n).sum(1)).reshape(rows, 46); n = n.reshape(rows, 46, 3)
            for _ in range(8): k = np.pad(up, 1, "edge"); up = np.maximum(up * .98, (k[:-2, 1:-1] + k[2:, 1:-1] + k[1:-1, :-2] + k[1:-1, 2:] + 2 * up) / 6)
            for _ in range(14): k = np.pad(n, ((1, 1), (1, 1), (0, 0)), "edge"); n = (k[:-2, 1:-1] + k[2:, 1:-1] + k[1:-1, :-2] + k[1:-1, 2:] + 2 * n) / 6
            G = G + n / (np.linalg.norm(n, axis=2, keepdims=True) + 1e-9) * up[..., None]
        w = worn(60, 46, PH, h); w = w if rows == 60 else np.stack([np.interp(np.linspace(-.012, PF - .012, 26), np.linspace(0, PH, 60), np.maximum.accumulate(w, 0)[:, c]) for c in range(46)], 1); G = G + n / (np.linalg.norm(n, axis=2, keepdims=True) + 1e-9) * w[..., None]      # the flap lies over it
        V[a:a + rows * 46] = G.reshape(-1, 3); a += rows * 46
    return V, F, U
SQUAT = dict(hip_L=78, hip_R=70, knee_L=80, knee_R=70, trunk=22, hip_out_L=6, hip_out_R=6, shoulder_L=35, shoulder_R=30, shoulder_out_L=29, shoulder_out_R=26, elbow_L=50, elbow_R=40, trunk_turn=8)       # what the cloth remembers: a morning of kneeling and bending
HERE = os.path.dirname(os.path.abspath(__file__))
def key(P, what):
    import inspect; h = hashlib.sha1(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fall.py"), "rb").read()); [h.update(inspect.getsource(f).encode()) for f in (shorts_cut, body_shell, simulate, into, shirt_cut, weights_near, memory, sewing) + ((sides, shell_top, film, pocket) if what == "film" else ())]; h.update(repr((CLOTH, WAIST, HEM, N, UP, DOWN, SQUAT, SHEET, PW, PH, PF)).encode()); h.update(P.V.astype("f4").tobytes()); h.update(np.load(HERE + "/src/brim.npz")["r"].tobytes() + repr(rig.LIFT).encode()); h.update(what.encode())
    return h.hexdigest()[:16]
def memory(P):
    """both garments cut, and as they lie when he squats; made once"""
    import person
    d = person.OUT + "/drape"; os.makedirs(d, exist_ok=True); f = f"{d}/cut_{key(P, 'memory')}.npz"
    if os.path.exists(f): return dict(np.load(f))
    V, W, Fb = body_shell(P); X, F, idx, pin = shorts_cut(P); Wx = weights_near(P, X, W, V); w = np.zeros(len(X)); w[pin] = 1; st = np.ones(len(X)); st[np.unique(idx[:, -8:].ravel())] = 16; st[np.unique(idx[:, :, idx.shape[2] // 2].ravel())] = 4; A, _ = simulate(P, "shorts", X, F, Wx, w, [(V, W, Fb)], SQUAT, stiff=st)
    S, G, Ws, TT, hem, neck, sl = shirt_cut(P); pn = np.zeros(len(S)); pn[neck] = 1; ed = edge_distance(S, G, [hem] + sl); ss = 1 + 5 * np.clip((.030 - ed) / .004, 0, 1); fore = W[:, [i for i, b in enumerate(P.names) if b.startswith("forearm")]].sum(1) > .5; B, _ = simulate(P, "shirt", S, G, Ws, pn, [(V, W, Fb[~fore[Fb].any(1)])], SQUAT, stiff=ss); fl = np.clip(np.maximum((.05 - ed) / .02, 8 * (Ws[:, [P.names.index(b + s) for b in ("upperarm", "forearm") for s in (".L", ".R")]].sum(1) - .15)), 0, 1)                     # sleeves and hems are ironed flat
    armw = Ws[:, [P.names.index(b + s) for b in ("upperarm", "forearm") for s in (".L", ".R")]].sum(1); pn = np.maximum(pn, .04 * np.clip((.030 - ed) / .010, 0, 1) * np.clip((armw - .5) / .3, 0, 1))      # the hem of the sleeve is two layers and keeps its round shape about the arm
    out = dict(shirt_flat=fl, shirt_stiff=ss, V=V, W=W, Fb=Fb, shorts_cut=X, shorts_F=F, shorts_idx=idx, shorts_W=Wx, shorts_pin=w, shorts_stiff=st, shorts_mem=A, shirt_cut=S, shirt_F=G, shirt_W=Ws, shirt_uv=TT, shirt_neck=np.array(neck), shirt_pin=pn, shirt_mem=B, shirt_edge=ed, **dict(zip(("shirt_along", "shirt_arm", "shirt_top"), sewing(P, S, G, Ws, [hem] + sl, ed)))); np.savez_compressed(f, **out); return out
def quick(P):
    """the clothes moved with the bones only: no folds of this pose, but he is dressed at once"""
    import person
    M = memory(P); T = np.stack([P.M[b] for b in P.names]); return M | dict(shorts=person.skin(M["shorts_cut"], M["shorts_W"], T), shirt=person.skin(M["shirt_cut"], M["shirt_W"].astype("f8"), T))
def sides(P, W, Ws, T):
    """for fall.py: 1 the arm, 2 the trunk, 0 either; for the points of the shirt and the triangles it falls on"""
    k = [i for i, b in enumerate(P.names) if b.startswith(("upperarm", "forearm", "hand"))]; a, c = W[:, k].sum(1), Ws[:, k].sum(1); return dict(side=np.where(c > .75, 1, np.where(c < .25, 2, 0)), shell_side=np.where(a[T].mean(1) > .6, 1, np.where(a[T].mean(1) < .4, 2, 0)))
def shell_top(P, M):
    """what the shirt lies on above the shorts: trunk and upper arms (the hem would hook itself over a forearm that ends without a hand)"""
    W, Fb = M["W"], M["Fb"]; fore = W[:, [i for i, b in enumerate(P.names) if b.startswith("forearm")]].sum(1) > .5; Fb = Fb[~fore[Fb].any(1)]; arm = W[:, [i for i, b in enumerate(P.names) if b.startswith(("upperarm", "forearm"))]].sum(1); return Fb[~((M["V"][:, 2] < 1.02) & (arm < .3))[Fb].all(1)]
def solve(name, X, F, pins, pin, shell, tri, **more):
    """one run of fall.py over given pictures of the body; gives the cloth at every picture"""
    import person, subprocess, tempfile
    job = dict(X=X, F=F, shell=shell.astype("f4"), shell_T=tri, pin=pin, pin_at=pins.astype("f4")) | {"p_" + k: v for k, v in (CLOTH[name] | {k: v for k, v in more.items() if np.isscalar(v)}).items()} | {k: v for k, v in more.items() if not np.isscalar(v)}
    with tempfile.TemporaryDirectory(dir=person.OUT) as d: np.savez(d + "/job.npz", **job); env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}; subprocess.run([os.environ.get("PERSON_PYTHON", "python"), os.path.join(os.path.dirname(os.path.abspath(__file__)), "watch.py"), d + "/job.npz", d + "/out.npz"], check=True, env=env); return np.load(d + "/out.npz")["X"]
def arms_clear(P, poses, step=4, shell=None, least=.012):
    """stops before a solve in which a forearm or a hand runs into hip, belly or thigh: the garment would hang on it. poses: angles for each picture. The skin's own surface says what is inside"""
    from mathutils.bvhtree import BVHTree
    V, W, Fb = shell if shell else [memory(P)[k] for k in ("V", "W", "Fb")]; at = lambda *b: [i for i, n in enumerate(P.names) if n.startswith(b)]; body = W[:, at("pelvis", "spine", "chest", "thigh")].sum(1) > .9; F = Fb[body[Fb].all(1)].tolist(); far = {}
    for i, a in enumerate(poses[::step]):
        m = rig.solve({k: v for k, v in a.items() if k not in ("travel", "sole")}, P.H, P.C); X = person_skin(V, W, np.stack([m[b] for b in P.names])); t = BVHTree.FromPolygons(X.tolist(), F)
        for s in (".L", ".R"):
            e = 9.
            for x in X[W[:, [j for j in at("forearm", "hand", *rig.FING) if P.names[j].endswith(s)]].sum(1) > .6][::2]:
                p, n, _, d = t.find_nearest(Vector(x)); e = min(e, d if d > .15 or (Vector(x) - p).dot(n) >= 0 else -d)      # nothing is deeper in him than 15 cm: beyond that it is the open neck that answers
            if e < far.get(s, (9, 0))[0]: far[s] = (float(e), i * step)
    print("  arm to hip, least over the movement: " + ", ".join("%s %.0f mm in picture %d" % (s[1], 1000 * v[0], v[1]) for s, v in far.items()), flush=True)
    if min(v[0] for v in far.values()) < least: raise SystemExit("an arm runs into the hip: not solved")
def person_skin(V, W, m):
    import person; return person.skin(V, W, m)
def film(P, poses, fps=60, before=.9, name=None, only=None):
    """cloth over a whole movement. poses: angles for each picture (motion.py). He takes the first pose from the rest pose in "before" seconds, then moves. Kept in ~/person_out/film. -> path of a folder: cut in memory(P), one file for each picture"""
    import person
    M = memory(P); cl = lambda a: {k: v for k, v in a.items() if not k.startswith(("grip", "wrist", "palm", "toes", "sole"))}; h = hashlib.sha1(json.dumps([cl(a) for a in poses], sort_keys=True, default=float).encode() + key(P, "film").encode() + repr((fps, before)).encode()).hexdigest()[:16]; d = f"{person.OUT}/film/{name or h}"; os.makedirs(d, exist_ok=True); json.dump(poses, open(d + "/poses.json", "w"), default=float)      # cloth does not know what fingers and toes do: they may change without solving again
    if os.path.exists(d + "/done.txt") and open(d + "/done.txt").read() == h: return d
    nb = int(before * fps); first = {k: v for k, v in poses[0].items() if k not in ("travel", "stand", "sole")}; hold = nb // 3; up = nb - hold; path = []
    for q in range(up): f = q / up; f = f * f * (3 - 2 * f); a = into({k: v for k, v in first.items() if k != "root"}, f); a["root"] = tuple(v * f for v in first["root"]); path.append(a)
    path += [first] * hold + [{k: v for k, v in a.items() if k not in ("travel", "sole")} for a in poses]; Ms = []; arms_clear(P, path)
    for a in path: m = rig.solve(a, P.H, P.C); Ms.append(np.stack([m[b] for b in P.names]))
    body = np.stack([person.skin(M["V"], M["W"], m) for m in Ms]); tr = lambda F: np.concatenate([F[:, [0, 1, 2]], F[:, [0, 2, 3]]]); run = dict(fps=fps, keep=0)
    A = solve("shorts", M["shorts_cut"], M["shorts_F"], np.stack([person.skin(M["shorts_cut"], M["shorts_W"], m) for m in Ms]), M["shorts_pin"], body, tr(M["Fb"]), memory=M["shorts_mem"], mem=.55, stiff=M["shorts_stiff"], **run)
    pk = [[pocket(M | dict(shorts=x), h)[:2] for h in (0, 1)] for x in A.astype("f8")]; n0, n1, n2 = body.shape[1], A.shape[1], len(pk[0][0][0]); sh = np.concatenate([body, A, np.stack([np.concatenate([q[0][0], q[1][0]]) for q in pk])], 1); T = np.concatenate([tr(shell_top(P, M)), tr(M["shorts_F"]) + n0, tr(pk[0][0][1]) + n0 + n1, tr(pk[0][1][1]) + n0 + n1 + n2])
    C = M["shirt_cut"]; k = np.clip(1 - 3 * M["shirt_W"][:, [P.names.index(b + s) for b in ("upperarm", "forearm") for s in (".L", ".R")]].sum(1), 0, 1); ease = C.astype("f8").copy(); ease[:, 1] = MID + (C[:, 1] - MID) * (1 + .050 * k); ease[:, 2] = C[:, 2] - np.clip(1.40 - C[:, 2], 0, 1) * .035 * k      # more cloth than the body needs, 5 in 100 across and 3.5 in 100 down: it falls from chest and shoulder blades and breaks at the waist
    B = solve("shirt", M["shirt_cut"], M["shirt_F"], np.stack([person.skin(M["shirt_cut"], M["shirt_W"].astype("f8"), m) for m in Ms]), M["shirt_pin"], sh, T, rest=ease, memory=M["shirt_mem"], mem_w=.30 * (1 - M["shirt_flat"]), stiff=M["shirt_stiff"], **sides(P, np.r_[M["W"], np.zeros((sh.shape[1] - n0, len(P.names)))], M["shirt_W"], T), **run)
    for i, a in enumerate(poses):
        if only in (None, i): np.savez(f"{d}/{i:04d}.npz", shorts=A[nb + i], shirt=B[nb + i])
    open(d + "/done.txt", "w").write(h); return d
def picture(P, d, i): Z = np.load(f"{d}/{i:04d}.npz"); M = memory(P); s = Z["shorts"].astype("f8"); return json.load(open(d + "/poses.json"))[i], M | dict(shorts=s, shirt=flat_hem(M, even(Z["shirt"].astype("f8"), M["shirt_F"]), s))
def drape(P):
    """-> everything about both garments for the pose P stands in: he takes it, holds it for half a second, and the cloth comes to rest"""
    a = {k: v for k, v in P.angles.items() if k != "stand"}; a.setdefault("root", tuple(float(v) for v in (P.M["pelvis"] @ np.r_[P.H["pelvis"], 1])[:3] - P.H["pelvis"])); n = 32; d = film(P, [a] * n, name="still_" + hashlib.sha1(json.dumps({k: v for k, v in a.items() if not k.startswith(("grip", "wrist", "palm", "toes", "sole"))}, sort_keys=True, default=float).encode()).hexdigest()[:10], only=n - 1); return picture(P, d, n - 1)[1]
def flat_hem(D, X, under, low=.035, k=70):
    """the shirt's hem is two layers and two rows of stitches: it does not turn up at one spot, as the solver's single cloth does. The last 3.5 cm are smoothed; the edge itself only along its run, so that it keeps its height"""
    F, e = D["shirt_F"], np.concatenate([D["shirt_F"][:, [j, (j + 1) % 4]] for j in range(4)]); e = e[e[:, 0] != e[:, 1]]; u, c = np.unique(np.sort(e, 1), axis=0, return_counts=True); u = u[c == 1]; rim = np.zeros(len(X), bool); rim[u.ravel()] = 1
    w = np.clip((low - D["shirt_edge"]) / (.4 * low), 0, 1) * (D["shirt_cut"][:, 2] < 1.05); w = (w * w * (3 - 2 * w))[:, None]; nb = neighbours(F, len(X)); cnt = np.maximum(np.bincount(u.ravel(), minlength=len(X)), 1)[:, None]
    for _ in range(k):
        a = np.zeros_like(X); np.add.at(a, u[:, 0], X[u[:, 1]]); np.add.at(a, u[:, 1], X[u[:, 0]]); X = X + .5 * w * (np.where(rim[:, None], a / cnt, nb @ X) - X)
    import wear; f = np.where(w[:, 0] > 0)[0]; X[f] = push(wear.tree(under, D["shorts_F"]), X[f], .0025, np.ones(len(f), bool)); return X
def tucked(D, X, gap=.0055):
    """X, points of the shorts or of a pocket as they are drawn: what lies under the shirt is pressed in behind it. The solver laid the shirt over smooth shorts; the creases and the pockets' edges come on only when they are drawn, and stood through the shirt as light specks. Outwards the shorts are drawn 1.1 mm thick and the pocket 1.2"""
    import wear
    S, F = D["shirt"], D["shirt_F"]; T = wear.tree(S, F); e = np.concatenate([F[:, [j, (j + 1) % 4]] for j in range(4)]); u, c = np.unique(np.sort(e, 1), axis=0, return_counts=True); r = np.unique(u[c == 1]); r = r[D["shirt_cut"][r, 2] < 1.05]; m = S[r].mean(0)
    turn = lambda V: np.arctan2(V[:, 1] - m[1], V[:, 0] - m[0]); o = np.argsort(turn(S[r])); hem = np.interp(turn(X), turn(S[r])[o], S[r][o, 2], period=2 * np.pi); under = np.clip((X[:, 2] - hem) / .006 + .5, 0, 1); deep = np.clip((X[:, 2] - hem - .01) / .03, 0, 1)      # well above the hem nobody sees how deep
    q = S[F].mean(1); n = np.cross(S[F[:, 2]] - S[F[:, 0]], S[F[:, 3]] - S[F[:, 1]]); low = q[:, 2] < m[2] + .1; sg = np.sign((n[low, :2] * (q[low, :2] - m[:2])).sum()); X = X.copy()
    for i in np.where(under > 0)[0]:
        h = T.find_nearest(Vector(X[i]), .05)
        if h[0] is not None: k = sg * np.array(h[1]); X[i] -= k * max(0., (X[i] - np.array(h[0])) @ k + gap + .008 * deep[i]) * under[i]
    return X
def even(X, F, k=4):
    """takes the tremble of single points out of a cloth and leaves its folds"""
    nb = neighbours(F, len(X)); e = np.concatenate([F[:, [k, (k + 1) % 4]] for k in range(4)]); u, c = np.unique(np.sort(e, 1), axis=0, return_counts=True); free = np.ones(len(X)); free[u[c == 1].ravel()] = 0; free = free[:, None]
    for _ in range(k):
        for w in (.5, -.52): X = X + w * free * (nb @ X - X)
    return X
