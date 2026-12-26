"""The drawn solids of one or more sections, for the tests of sentences that say why. Reads v2/out/<section>.json (places) and v2/mesh/<section>.npz (shapes); changes nothing.
S = Solids("kdrive", "knee"); S["kdrive/screw"] -> list of placed manifolds, one for each piece
gap(A, B): smallest distance between two groups of pieces, mm (up to 5). bite(A, B): shared volume, mm3
way(A, B, d, far): pushes A along d (a unit vector, mm of travel up to far) out of its place: the largest shared volume with B on the way beyond what they share at rest, and the travel where it stands. Steps of .25 mm at most, so no wall thicker than that is jumped over
turn(A, B, point, axis, degrees): the same for a turn about an axis"""
import json, os, sys
import numpy as np, manifold3d as m3
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
def closed(V, F):
    """a closed solid from the packed triangles: points that fall together within .1, 1 or 10 thousandths of a mm are one"""
    for d in (4, 3, 2):
        U, i = np.unique(np.round(V, d), axis=0, return_inverse=True); f = i.reshape(-1)[F]; f = f[(f[:, 0] != f[:, 1]) & (f[:, 1] != f[:, 2]) & (f[:, 0] != f[:, 2])]
        try: m = m3.Mesh(U.astype("f4"), f.astype("u4")); m.merge(); s = m3.Manifold(m)
        except Exception: continue
        if s.status() == m3.Error.NoError and s.volume() > 0: return s
    return m3.Manifold()
class Solids(dict):
    def __init__(self, *sections, root=R):
        self.names = {}
        for m in sections:
            z = np.load(f"{root}/v2/mesh/{m}.npz"); L = json.load(open(f"{root}/v2/out/{m}.json"))["parts"]
            for p in L:
                k = f"{m}/{p['id']}"; V, F = z[p["id"] + ":v"], z[p["id"] + ":f"]; V = V / 1000. if V.dtype.kind == "i" else V.astype(float)      # packed as thousandths of a mm
                s = closed(V.reshape(-1, 3), F.reshape(-1, 3))
                self.names[k] = p["name"]; self[k] = [s.transform(np.array(T, float).reshape(3, 4)) for T in p["T"]]
                if s.is_empty(): print("NO CLOSED SOLID:", k, file=sys.stderr)
    def group(self, *keys):
        out = []
        for k in keys: k, _, n = k.partition("["); out += self[k] if not n else [self[k][int(n[:-1])]]
        return out
one = lambda A: m3.Manifold.batch_boolean(list(A), m3.OpType.Add) if len(A) > 1 else A[0]
def gap(A, B, most=5.): return min(a.min_gap(b, most) for a in A for b in B)
def bite(A, B): return sum((a ^ b).volume() for a in A for b in B if near(a, b))
def near(a, b, pad=0.):
    p, q = a.bounding_box(), b.bounding_box(); return all(p[i] - pad <= q[i + 3] and q[i] - pad <= p[i + 3] for i in range(3))
def way(A, B, d, far, step=.25):
    d = np.array(d, float) / np.linalg.norm(d); rest = bite(A, B); worst = (0., 0.)
    for t in np.arange(step, far + step / 2, step):
        v = bite([a.translate(d * t) for a in A], B) - rest
        if v > worst[0]: worst = (float(v), float(t))
    return worst
def turn(A, B, p, ax, deg, step=1.):
    ax = np.array(ax, float) / np.linalg.norm(ax); p = np.array(p, float); rest = bite(A, B); worst = (0., 0.); K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
    for t in np.linspace(0, deg, max(2, int(abs(deg) / step) + 1))[1:]:
        c = np.radians(t); M = np.eye(3) + np.sin(c) * K + (1 - np.cos(c)) * K @ K; T = np.c_[M, p - M @ p]; v = bite([a.transform(T) for a in A], B) - rest
        if v > worst[0]: worst = (float(v), float(t))
    return worst
def section(A, p, ax, u):
    """loops of the cut through p in the plane of the axis ax and u, as (along ax, along u)"""
    ax, u = (np.array(q, float) / np.linalg.norm(q) for q in (ax, u)); n = np.cross(ax, u); M = np.stack([ax, u, n]); T = np.c_[M, -M @ np.array(p, float)]; out = []
    for a in A: out += [np.array(q) for q in a.transform(T).slice(0.).to_polygons()]
    return out
def free(A, B, p, d, far, planes=12, least=.01):
    """how far A slides along d (mm, up to far) until it strikes B: (mm, which of B, which of A), or (None, None, None). A, B: {name: [solids]}. p: a point on the line of sliding.
    Looked at in `planes` cuts through that line, 15 degrees apart: in every cut each point of A runs straight along d, so in the cut the sum is exact; only something narrower than the angle between two cuts could be missed. least: mm2 of new overlap that count as a blow"""
    import shapely; from shapely import affinity; from shapely.ops import unary_union
    d = np.array(d, float) / np.linalg.norm(d); u = np.cross(d, [0, 0, 1.] if abs(d[2]) < .9 else [0, 1., 0]); u /= np.linalg.norm(u); w = np.cross(d, u); best = (None, None, None)
    def cut(S, n):
        out = {}
        for k, P in S.items():
            L = [shapely.Polygon(q) for q in section(P, p, d, n) if len(q) > 2]; L = [q if q.is_valid else q.buffer(0) for q in L]; g = shapely.Polygon()
            for q in sorted(L, key=lambda q: -q.area): g = g.symmetric_difference(q)      # holes lie inside their outline
            if g.area > 1e-6: out[k] = g
        return out
    for j in range(planes):
        c = np.pi * j / planes; n = np.cos(c) * u + np.sin(c) * w; a, b = cut(A, n), cut(B, n)
        for x, ga in a.items():
            for y, gb in b.items():
                end = far if best[0] is None else best[0]; l, h = ga.bounds, gb.bounds
                if l[1] >= h[3] or l[3] <= h[1] or l[0] >= h[2] or l[2] + end <= h[0]: continue
                r = ga.intersection(gb).area; f = lambda t: affinity.translate(ga, t, 0).intersection(gb).area - r > least; t0 = 0.; hit = None
                while t0 < end:
                    t1 = min(t0 + .1, end)
                    if f(t1): hit = (t0, t1); break
                    t0 = t1
                if hit is None: continue
                s, v = hit
                while v - s > .002: m = (s + v) / 2; s, v = (s, m) if f(m) else (m, v)
                if best[0] is None or v < best[0]: best = (round(float(v), 2), y, x)
    return best
