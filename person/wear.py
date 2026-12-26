"""BOOT, SOCK, CAP and HAIR: placed on the body in the rest pose; they move with the bones, the hair with the skin it grows from."""
import os, numpy as np
from mathutils import Vector
from mathutils.bvhtree import BVHTree
SRC = os.path.dirname(os.path.abspath(__file__)) + "/src/"
smooth = lambda x, a, b: (lambda t: t * t * (3 - 2 * t))(np.clip((np.asarray(x, float) - a) / (b - a), 0, 1))
def tree(V, F): return BVHTree.FromPolygons([tuple(v) for v in V], [tuple(int(i) for i in f) for f in F])
def refined(V, F):
    """one step of the rounding the picture gives the skin (Catmull and Clark): what lies on him must fit the round leg that is drawn, not the coarse cage, whose corners stand up to 4 mm outside it where the sock sits (measured)"""
    n = len(V); e = np.sort(np.concatenate([F[:, [k, (k + 1) % 4]] for k in range(4)]), 1); u, inv, cnt = np.unique(e, axis=0, return_inverse=True, return_counts=True); inv = inv.ravel(); f = V[F].mean(1); m = V[u].mean(1); s = np.zeros((len(u), 3)); np.add.at(s, inv, np.tile(f, (4, 1))); E = np.where((cnt == 2)[:, None], (m + s / np.maximum(cnt, 1)[:, None]) / 2, m)
    q, r, k = np.zeros((n, 3)), np.zeros((n, 3)), np.zeros(n); fk = np.zeros(n); [(np.add.at(q, F[:, j], f), np.add.at(fk, F[:, j], 1)) for j in range(4)]; [(np.add.at(r, u[:, j], m), np.add.at(k, u[:, j], 1)) for j in (0, 1)]; rim = np.zeros(n, bool); rim[u[cnt == 1].ravel()] = True; g = np.maximum(k, 1)[:, None]; X = np.where(rim[:, None] | (k == 0)[:, None], V, (q / np.maximum(fk, 1)[:, None] + 2 * r / g + (g - 3) * V) / g); i = inv.reshape(4, -1) + n; c = n + len(u) + np.arange(len(F))
    return np.concatenate([X, E, f]), np.concatenate([np.stack([F[:, j], i[j], c, i[(j - 1) % 4]], 1) for j in range(4)])
def boot(P):
    Z = np.load(SRC + "boot.npz"); V = Z["V"].astype("f8"); an = P.H["foot.L"]; f = P.W[:, P.names.index("foot.L")] + P.W[:, P.names.index("toes.L")] > .6; q = P.V[f]; c, s = np.cos(.10), np.sin(.10); V[:, 1] -= .004; V = np.c_[V[:, 0] * c - V[:, 1] * s, V[:, 0] * s + V[:, 1] * c, V[:, 2]]
    V += [q[:, 0].min() - .019, an[1] - .008, 0]
    up = smooth(V[:, 2], .085, .170); V[:, 1] += .0105 * up; V[:, 0] += .0165 * up * smooth(V[:, 0], an[0] - .030, an[0] + .025)      # the scan's shaft stood 10 mm beside his ankle and its tongue 15 mm inside the shin (measured): shaft and tongue are laid round the leg
    W = np.zeros((len(V), len(P.names))); t = smooth(V[:, 0], P.H["toes.L"][0] - .022, P.H["toes.L"][0] + .026) * smooth(V[:, 2], .16, .10); sh = .8 * smooth(V[:, 2], .115, .195); W[:, P.names.index("toes.L")] = t; W[:, P.names.index("shin.L")] = sh * (1 - t); W[:, P.names.index("foot.L")] = (1 - sh) * (1 - t); return V, W, Z["F"], Z["T"][Z["F"]]
def sole(V, H):
    """the points of the boot that meet the ground when it rolls from heel to toe, as rig.SOLES wants them"""
    import rig; f = H["foot.L"]; t = H["toes.L"][0]; q = rig.touching(V[V[:, 2] < .06]); return [("toes.L" if x > t else "foot.L", (x - f[0], y - f[1], z)) for x, y, z in q]
def sock(P, z0=.165, z1=.268, n=600, m=110, seed=2):
    """thick wool, ribbed, pushed down a little over the boot"""
    rng = np.random.default_rng(seed); own = P.Z["F_body"]; own = own[(P.W[:, [P.names.index(b) for b in ("shin.L", "foot.L", "toes.L", "thigh.L")]].sum(1) > .5)[own].all(1)]; T = tree(*refined(*refined(P.V, own))); a = np.linspace(0, 2 * np.pi, n, endpoint=False); X = []; ph = rng.uniform(0, 6.28, 8)
    B = boot(P); TB = tree(B[0], B[2]); st = max(1, n // 100); js = np.arange(0, n, st)
    ba = np.arctan2(B[0][:, 1] - P.H["foot.L"][1], B[0][:, 0] - P.H["foot.L"][0]); br = np.hypot(B[0][:, 1] - P.H["foot.L"][1], B[0][:, 0] - P.H["foot.L"][0]); rim = np.array([B[0][(np.abs(np.angle(np.exp(1j * (ba - t)))) < .15) & (br < .09), 2].max() for t in a[js]]); rim = np.minimum(rim, np.minimum(np.roll(rim, 1), np.roll(rim, -1)))
    for _ in range(6): rim = (np.roll(rim, 1) + 2 * rim + np.roll(rim, -1)) / 4                       # the boot's edge is higher in front than behind
    def inner(z, c):
        r = []
        for t, e in zip(a[js], rim): d = Vector((np.cos(t), np.sin(t), 0)); h = TB.ray_cast(Vector((c[0], c[1], min(z, e - .016))) + d * .15, -d, .15); r.append(.15 - h[3] if h[0] else 9.)      # the boot's outside there, less its leather and padding
        r = np.array(r); r = np.minimum(r, np.minimum(np.roll(r, 1), np.roll(r, -1)))
        for _ in range(6): r = (np.roll(r, 1) + 2 * r + np.roll(r, -1)) / 4
        w = lambda v: np.interp(np.arange(n), np.r_[js, n], np.r_[v, v[0]]); return w(r) - .0065, smooth(z, w(rim) + .030, w(rim) - .002)
    for i in range(m + 6):
        k = i if i <= m else 0; z = z1 + (z0 - z1) * k / m; c = np.array([np.interp(z, [.11, .525], [P.H["foot.L"][0], P.H["shin.L"][0]]), np.interp(z, [.11, .525], [P.H["foot.L"][1], P.H["shin.L"][1]]), z]); r = np.zeros(n)
        for j in range(0, n, 6): d = Vector((np.cos(a[j]), np.sin(a[j]), 0)); h = T.ray_cast(Vector(c) + d * .15, -d, .15); r[j] = .15 - h[3] if h[0] else .05
        r = np.interp(np.arange(n), np.arange(0, n + 1, 6), np.r_[r[::6], r[0]]); rib = .00105 * (1 - .85 * smooth(z, z1 - .006, z1 - .001)) * np.sign(np.sin(75 * a)) * np.abs(np.sin(75 * a)) ** .6; low = smooth(z, .245, .19); r = r - .0015 * low; fold = smooth(z, .252, .236) * smooth(z, .214, .228) * .0019 * np.maximum(0, np.sin((z - .226) / .013 * 2 * np.pi + 1.1 * np.sin(a + ph[0]) + .7 * np.sin(2 * a + ph[1]) + .4 * np.sin(5 * a + ph[3]))) ** 1.5 * (.65 + .35 * np.sin(3 * a + ph[2])); q = r + .0024 + fold + .0013 * smooth(z, z1 - .013, z1 - .010) - .0016 * smooth(z, z1 - .026, z1 - .002); rb = rib * (1 - .25 * low) * (1 + .3 * np.sin(4 * a + 60 * z + ph[5]) * np.sin(9 * a + ph[6]))      # the ribs run all round and down into the boot
        ri, t = inner(z, c); q = q + t * (np.minimum(0, ri - q) - .002 * np.clip(np.cos(a) * 1.6 - .3, 0, 1)) + rb                            # inside the boot it lies against the leather, and in front behind the tongue
        if k == 0 and i == 0: top = q
        if i > m: j = i - m - 1; w = (.80, .35, 0., 0., 0.)[j]; q = (1 - w) * (r + .0006) + w * top; z = z1 + (.0009, .0011, 0., -.004, -.009)[j]            # a rounded edge as thick as the knitting, turned in
        X.append(np.c_[c[0] + q * np.cos(a), c[1] + q * np.sin(a), np.full(n, z) - .0024 * np.sin(2 * a + ph[4]) - .0019 * np.sin(3 * a + ph[5]) - .0009 * np.sin(7 * a + ph[6])])
    X = np.array(X[:m:-1] + X[:m + 1]); M = len(X); i, j = np.mgrid[:M - 1, :n]; i, j = i.ravel(), j.ravel(); F = np.stack([i * n + j, (i + 1) * n + j, (i + 1) * n + (j + 1) % n, i * n + (j + 1) % n], 1); U = np.stack([np.stack([j / n, i], 1), np.stack([j / n, i + 1], 1), np.stack([(j + 1) / n, i + 1], 1), np.stack([(j + 1) / n, i], 1)], 1).astype(float); U[..., 1] = np.maximum(0, U[..., 1] - 5) * (z1 - z0) / m
    V = X.reshape(-1, 3); W = np.zeros((len(V), len(P.names))); s = smooth(V[:, 2], .10, .17); W[:, P.names.index("shin.L")] = s; W[:, P.names.index("foot.L")] = 1 - s; return V, W, F, U
NAIL = {"thumb": ((9039, 9038, 9036, 9037), (9035, 9034)), "index": ((9085, 8365, 8364, 8362, 9084, 8363), (8361, 8360)), "middle": ((8550, 9123, 9122, 8551, 8549, 8548), (8547, 8546)), "ring": ((8736, 9161, 9160, 8737), (8735, 8734)), "little": ((9198, 8921, 9199, 8923), (8920,))}      # faces of the left hand's nails in body.npz: plate, free edge
def nails(Z, V):
    """which faces of the skin are nail: 0 skin, 1 plate, 2 free edge. The right hand's are found as the mirror of the left's"""
    from mathutils.kdtree import KDTree
    F = Z["F_body"]; c = V[F].mean(1); k = KDTree(len(c)); [k.insert(p, i) for i, p in enumerate(c)]; k.balance(); mid = (Z["eye_V"][:, 1].min() + Z["eye_V"][:, 1].max()) / 2; out = np.zeros(len(F), "i4"); far = 0.
    for plate, edge in NAIL.values():
        for q, m in ((plate, 1), (edge, 2)):
            for i in q: _, j, d = k.find((c[i, 0], 2 * mid - c[i, 1], c[i, 2])); out[[i, j]] = m; far = max(far, d)
    print("nails: %d faces, the right hand's found within %.1f mm of the mirror" % ((out > 0).sum(), 1000 * far)); return out
def eyeballs(Z):
    """MakeHuman's eye has a clear shell in front of the ball whose place on the picture is plain black: left out -> faces, places on the picture"""
    U = Z["eye_T"][Z["eye_U"]]; ball = ~((U[..., 0] > .86) & (U[..., 1] < .14)).all(1); return Z["eye_F"][ball], U[ball]
def cap(P):
    """the cap comes in its true size; it is turned and moved until it sits on the skull"""
    Z = np.load(SRC + "cap.npz"); V = Z["V"].astype("f8"); hd = P.W[:, P.names.index("head")] > .9; q = P.V[hd]; top = q[:, 2].max(); band = q[np.abs(q[:, 2] - (top - .085)) < .012]; lo, hi = band.min(0), band.max(0); l, w = (hi - lo)[:2]; b = V[(np.abs(V[:, 2]) < .012) & (V[:, 0] < .0825)]
    sy = (w + .013) / np.ptp(b[:, 1]); sx = (l + .015) / np.ptp(b[:, 0]); print("cap: head %.3f x %.3f, cap scaled by %.3f and %.3f" % (l, w, sx, sy)); mid = (b[:, 0].max() + b[:, 0].min()) / 2; V = np.c_[(V[:, 0] - mid) * sx, V[:, 1] * sy, V[:, 2] * .96]; e = b[:, 0].max() * sx - mid * sx - .004; f = np.maximum(0, V[:, 0] - e); V[:, 0] -= .17 * f * f / (f + .012); t = np.radians(-2); c, s = np.cos(t), np.sin(t); V = np.c_[V[:, 0] * c - V[:, 2] * s, V[:, 1], V[:, 0] * s + V[:, 2] * c]
    V += [(lo[0] + hi[0]) / 2 + .001, (lo[1] + hi[1]) / 2, top + .009 - V[:, 2].max()]; W = np.zeros((len(V), len(P.names))); W[:, P.names.index("head")] = 1; return V, W, Z["F"], Z["T"][Z["F"]], Z["M"]
def covered(P, V, F):
    """points of the head that lie well under the cap"""
    T = tree(V, F); hd = np.where((P.W[:, P.names.index("head")] > .5) & (P.V[:, 2] > P.J["l-eye"][2] + .02))[0]; q = P.V[hd]; c = np.array([(q[:, 0].min() + q[:, 0].max()) / 2, (q[:, 1].min() + q[:, 1].max()) / 2, q[:, 2].max() - .10]); out = np.zeros(len(P.V), bool)
    for i in hd:
        d = P.V[i] - c; d /= np.linalg.norm(d); out[i] = all(T.ray_cast(Vector(c + [0, 0, -k]), Vector(d), .3)[0] is not None for k in (0., .012, .022))
    return out
# ------------------------------------------------ hair: strands with their feet in the skin
def sample(V, F, dens, rng):
    """feet of strands: face and weights in it. dens: strands per square metre at each point"""
    T = np.concatenate([F[:, [0, 1, 2]], F[:, [0, 2, 3]]]); d = dens[T]; A = np.linalg.norm(np.cross(V[T[:, 1]] - V[T[:, 0]], V[T[:, 2]] - V[T[:, 0]]), axis=1) / 2; mx = d.max(1); n = rng.poisson(A * mx); f = np.repeat(np.arange(len(T)), n); r = rng.random((len(f), 2)); q = np.sqrt(r[:, 0]); b = np.c_[1 - q, q * (1 - r[:, 1]), q * r[:, 1]]; k = rng.random(len(f)) * mx[f] < (d[f] * b).sum(1); return T[f[k]], b[k]
def normals(V, F): n = np.cross(V[F[:, 2]] - V[F[:, 0]], V[F[:, 3]] - V[F[:, 1]]); N = np.stack([sum(np.bincount(F[:, k], n[:, j], len(V)) for k in range(4)) for j in range(3)], 1); return N / (np.linalg.norm(N, axis=1, keepdims=True) + 1e-12)
def grow(P, seed=11):
    """-> list of (name, feet, their weights, strands in the rest pose (n,k,3), radius)"""
    rng = np.random.default_rng(seed); V, F = getattr(P, "drawn", P.V), P.F; N = normals(V, F); nm = P.names; w = lambda *b: P.W[:, [nm.index(x) for x in b]].sum(1); z = V[:, 2]; x = V[:, 0]; hd = w("head"); top = V[hd > .9, 2].max(); eye = P.J["l-eye"]; ym = (eye[1] + P.J["r-eye"][1]) / 2; y = np.abs(V[:, 1] - ym); ez, ex = eye[2], eye[0]; mouth = P.J["mouth"]; out = []
    def lay(name, dens, length, lean, radius, k=5, curl=0., spread=.25, var=.3, lift=.5):
        T, b = sample(V, F, dens, rng); p = np.einsum("ij,ijk->ik", b, V[T]); n = np.einsum("ij,ijk->ik", b, N[T]); n /= np.linalg.norm(n, axis=1, keepdims=True); L = np.einsum("ij,ij->i", b, np.broadcast_to(length, len(V))[T]) * np.minimum(np.exp(rng.normal(0, var, len(T))), 1.7); g = lean(p, n) + rng.normal(0, spread, (len(T), 3)); g = g - (g * n).sum(1, keepdims=True) * n; g /= np.linalg.norm(g, axis=1, keepdims=True) + 1e-9; s = np.linspace(0, 1, k); side = np.cross(n, g); ph = rng.uniform(0, 6.28, len(T))
        out_ = lift * .85 * s ** .8; along = s ** 1.25 * (1 - .35 * lift); C = p[:, None] - n[:, None] * .0004 + (n[:, None] * out_[None, :, None] + g[:, None] * along[None, :, None]) * L[:, None, None]; C += (side[:, None] * np.sin(s * 3 + ph[:, None])[..., None] + n[:, None] * np.cos(s * 2.2 + ph[:, None])[..., None] * .4) * (curl * L[:, None] * s)[..., None]; out.append((name, T, b, C, radius)); return len(T)
    v = lambda p, a, b, c: np.c_[np.broadcast_to(a, len(p)), np.broadcast_to(b, len(p)), np.broadcast_to(c, len(p))]
    # beard: ten days old; dense on chin and lip, thin on the cheek
    low = smooth(z, ez - .030, ez - .062); neck = smooth(z, P.J["neck"][2] + .012, P.J["neck"][2] + .050); front = smooth(x, ex - .100, ex - .070); lips = np.exp(-(((z - (mouth[2] - .002)) / .0085) ** 2 + (y / .028) ** 2) ** 3) * (x > ex - .01); cheek = smooth(z - .45 * (.060 - np.minimum(y, .06)), ez - .040, ez - .058); nose = np.exp(-((y / .021) ** 2 + ((z - (mouth[2] + .036)) / .019) ** 2) ** 2) * (x > ex); d = hd * low * neck * front * cheek * (1 - np.clip(lips * 1.2, 0, 1)) * (1 - np.clip(nose * 1.3, 0, 1)); stache = smooth(z, mouth[2] + .004, mouth[2] + .009) * smooth(z, mouth[2] + .027, mouth[2] + .019) * smooth(y, .034, .026) * (x > ex)
    side = smooth(y, .052, .064) * smooth(z, ez + .04, ez + .02) * smooth(z, ez - .055, ez - .03) * smooth(x, ex - .088, ex - .076) * smooth(x, ex - .030, ex - .055); n1 = lay("beard", 1.05e6 * np.maximum(np.maximum(d, hd * stache), .9 * hd * side), .0034, lambda p, n: v(p, -.35, .6 * np.sign(p[:, 1] - ym), -1.), .000034, curl=.16, var=.32, lift=.70)
    # the short hair that shows below the cap
    ear = np.clip(1.4 * np.exp(-(((x - (ex - .098)) / .024) ** 2 + ((z - (ez - .012)) / .034) ** 2) ** 2) * smooth(y, .060, .070), 0, 1); n2 = lay("hair", 1.5e6 * w("neck", "head") * smooth(x, ex - .078, ex - .092) * smooth(z, ez - .072, ez - .045) * (1 - ear) * smooth(z, ez + .034, ez + .022), .0065 + .004 * smooth(z, ez - .05, ez + .03), lambda p, n: v(p, -.7, 0., -1.), .000038, curl=.10, var=.18, lift=.26)
    a = (y - .012) / .036; line = ez + .0165 + .007 * np.sin(np.clip(a, 0, 1) * 2.2) - .003 * np.clip(a, 0, 1) ** 2; n3 = lay("brow", 2.6e6 * hd * (x > ex - .02) * np.exp(-((z - line) / .0042) ** 4) * smooth(a, -.05, .08) * smooth(a, 1.05, .8), .0075, lambda p, n: v(p, -.2, 1.5 * np.sign(p[:, 1] - ym), .45 - 18 * np.maximum(0, np.abs(p[:, 1] - ym) - .030)), .000034, curl=.05, var=.25, lift=.30)
    leg = w("shin.L") * smooth(z, .20, .27) + w("thigh.L") * smooth(z, .74, .62); knee = np.exp(-((z - .530) / .035) ** 2) * smooth(x, .02, .045); patch = .55 + .45 * np.sin(61 * z + 23 * V[:, 1] + 1.3) * np.sin(47 * x - 38 * z + .4) + .35 * np.sin(140 * V[:, 1] + 90 * z); d4 = np.clip(leg * (.18 + .82 * smooth(z, .60, .49)) * (1 + .4 * smooth(x, -.02, .03)) * (1 - .92 * knee) * patch, 0, 2)      # sparse on the thigh, nearly none on the kneecap, in uneven patches
    n4 = lay("legs.1", 7.0e4 * d4, .0150, lambda p, n: v(p, -.22, .25 * n[:, 1], -1.), .000036, k=7, curl=.13, spread=.26, var=.38, lift=.26) + lay("legs.2", 8.0e4 * d4, .0075, lambda p, n: v(p, -.22, .25 * n[:, 1], -1.), .000021, k=5, curl=.10, spread=.30, var=.40, lift=.30)
    for s in (".L", ".R"): el, ha = P.H["forearm" + s], P.H["hand" + s]; ax = (ha - el) / np.linalg.norm(ha - el); lay("arm" + s, .75e5 * w("forearm" + s, "forearm_twist" + s) * (.35 + .65 * smooth(N[:, 2], -.3, .5)), .0125, lambda p, n, ax=ax: ax[None] + .6 * np.cross(n, ax), .000028, k=6, curl=.12, spread=.28, var=.36, lift=.25); hb = np.clip(P.hair_back(s), 0, 1); lay("hand" + s, 5.5e4 * hb, .0085, lambda p, n, ax=ax: ax[None] + .8 * np.cross(n, ax), .000024, k=5, curl=.10, spread=.25, var=.35, lift=.30)
    print("strands: beard %d, head %d, brows %d, legs %d" % (n1, n2, n3, n4)); return out
def painted(P):
    """for the light man: how thickly beard, short hair and brows stand at each point of the skin, 0 to 1"""
    d = np.zeros(len(P.V)); a = np.zeros(len(P.V)); q = np.linalg.norm(np.cross(P.V[P.F[:, 2]] - P.V[P.F[:, 0]], P.V[P.F[:, 3]] - P.V[P.F[:, 1]]), axis=1) / 8; [np.add.at(a, P.F[:, k], q) for k in range(4)]
    for name, T, b, C, r in P.hairs:
        full = dict(beard=3.6e6, hair=1.1e6, brow=1.6e6).get(name)
        if full: [np.add.at(d, T[:, k], b[:, k] / full) for k in range(3)]
    return np.clip(d / (a + 1e-9), 0, 1)
def paint_look(look):
    """a white and black picture of single short hairs where they stand"""
    m = look.Mt("paint"); h = m.n("Attribute", attribute_name="hair").outputs["Fac"]; s = m.n("TexNoise", Vector=m.scale(m.rest(), (1500., 1500., 330.)), Scale=1., Detail=2., Roughness=.6).outputs[0]; k = m.x("MULTIPLY", h, m.ramp(s, .30, .62, .45, 1.)); m.set(Base_Color=m.n("CombineColor", k, k, k).outputs[0]); return m.m
