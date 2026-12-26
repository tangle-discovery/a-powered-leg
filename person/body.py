"""THE BODY: an invented man, 1.80 m tall, made from the MakeHuman base mesh and shape targets (CC0).
  python person/body.py        reads $PERSON_SRC/mpfb2 (see person/fetch.sh), writes person/src/body.npz
Coordinates of the leg, in metres: x forward, y left, z up, ground z=0; the axis of the artificial leg is x=0, y=0, its knee z=.5.
The man stands straight on both legs, arms held a little away from the body."""
import json, gzip, os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SRC = os.environ.get("PERSON_SRC") or os.path.expanduser("~/person_work/src"); D = SRC + "/mpfb2/src/mpfb/data/"
HEIGHT = 1.80; KNEE_Z = .500; SOLE = .030                    # barefoot height; the leg's knee axis; how thick the boot is under the heel
# ------------------------------------------------ who he is: 45, does physical work, not an athlete, not a model
AGE, MUSCLE, WEIGHT = .30, .74, .70                            # 0 to 1 between MakeHuman's 'young' and 'old'; .5 is average for the other two
RACE = dict(caucasian=.72, african=.10, asian=.18)
SHAPE = {"nose/nose-scale-depth-incr": .25, "nose/nose-hump-incr": .30, "nose/nose-point-width-incr": .25, "nose/nose-scale-vert-incr": .12, "nose/nose-width2-incr": .2, "head/head-rectangular": .35, "head/head-age-incr": .30,
         "chin/chin-width-incr": .35, "chin/chin-prominent-incr": .15, "forehead/forehead-temple-decr": .15, "mouth/mouth-scale-horiz-incr": .2, "mouth/mouth-upperlip-volume-decr": .3, "eyebrows/eyebrows-trans-down": .35, "neck/neck-scale-horiz-incr": .15,
         "legs/lowerlegs-height-decr": 1.0, "legs/upperlegs-height-decr": .45, "stomach/stomach-tone-decr": .25, "stomach/stomach-pregnant-incr": .06}
for s in "lr": SHAPE |= {f"cheek/{s}-cheek-bones-incr": .25, f"cheek/{s}-cheek-inner-decr": .2, f"eyes/{s}-eye-bag-incr": .35, f"eyes/{s}-eye-eyefold-down": .3, f"eyes/{s}-eye-scale-decr": .18, f"legs/{s}-lowerleg-muscle-incr": .35, f"arms/{s}-lowerarm-muscle-incr": .3}
SHAPE |= {"torso/measure-shoulder-dist-decr": .6, "torso/torso-vshape-decr": .5, "torso/torso-muscle-dorsi-decr": .3, "torso/torso-muscle-pectoral-decr": .5, "torso/torso-scale-depth-decr": .25} | {f"arms/{s}-upperarm-{k}-decr": v for s in "lr" for k, v in (("shoulder-muscle", .9), ("muscle", .5))}      # a carpenter, not a wrestler: 355 mm between the shoulder joints instead of 397; nothing below the waist changes
SHAPE |= {"ears/l-ear-wing-incr": .3, "ears/r-ear-wing-incr": .18, "nose/nose-trans-out": .06, "eyes/l-eye-trans-up": .05, "mouth/mouth-trans-in": .05}     # nobody is symmetric
# ------------------------------------------------ MakeHuman bones -> ours
FING = {1: "thumb", 2: "index", 3: "middle", 4: "ring", 5: "little"}
def ours(b):
    s = b[-2:] if b[-2:] in (".L", ".R") else ""; k = b[:-2] if s else b
    if k in ("root", "pelvis", "special03"): return "pelvis"
    if k in ("spine05", "spine04"): return "spine"
    if k in ("spine03", "spine02"): return "chest"
    if k in ("spine01", "breast"): return "chest"
    if k.startswith("neck"): return "neck"
    for a, o in (("clavicle", "clavicle"), ("shoulder", "clavicle"), ("upperarm", "upperarm"), ("lowerarm01", "forearm"), ("lowerarm02", "forearm_twist"), ("wrist", "hand"), ("metacarpal", "hand"), ("upperleg", "thigh"), ("lowerleg", "shin"), ("foot", "foot"), ("toe", "toes")):
        if k.startswith(a): return o + s
    if k.startswith("finger"): return f"{FING[int(k[6])]}{k[8]}{s}"
    return "head"
def load():
    V, F, FT, T, gf, g, cur = [], [], [], [], [], {}, None
    for l in open(D + "3dobjs/base.obj"):
        a = l.split()
        if not a: continue
        if a[0] == "v": V.append([float(x) for x in a[1:4]])
        elif a[0] == "vt": T.append([float(x) for x in a[1:3]])
        elif a[0] == "g": cur = a[1]; g.setdefault(cur, set())
        elif a[0] == "f": q = [[int(i) - 1 for i in x.split("/")[:2]] for x in a[1:]]; F.append([x[0] for x in q]); FT.append([x[1] for x in q]); gf.append(cur); g[cur].update(F[-1])
    return np.array(V), F, FT, np.array(T), gf, {k: sorted(v) for k, v in g.items()}
def target(V, name, w):
    if w <= 0: return
    p = D + "targets/" + name + ".target.gz"
    for l in gzip.open(p, "rt"):
        a = l.split()
        if len(a) == 4 and a[0] != "#": V[int(a[0])] += w * np.array([float(x) for x in a[1:]])
def shape(V, height):
    age = dict(young=1 - AGE, old=AGE); mus = dict(averagemuscle=1 - (MUSCLE - .5) * 2, maxmuscle=(MUSCLE - .5) * 2); wei = dict(averageweight=1 - (WEIGHT - .5) * 2, maxweight=(WEIGHT - .5) * 2)
    for a, x in age.items():
        for r, y in RACE.items(): target(V, f"macrodetails/{r}-male-{a}", x * y)
        for m, y in mus.items():
            for w, z in wei.items():
                target(V, f"macrodetails/universal-male-{a}-{m}-{w}", x * y * z); target(V, f"macrodetails/height/male-{a}-{m}-{w}-{'max' if height > 0 else 'min'}height", x * y * z * abs(height)); target(V, f"macrodetails/proportions/male-{a}-{m}-{w}-idealproportions", x * y * z * .10)
    for k, w in SHAPE.items(): target(V, k, w)
    return V
def rot(axis, a):
    x, y, z = axis; c, s = np.cos(a), np.sin(a); return np.array([[c + x*x*(1-c), x*y*(1-c) - z*s, x*z*(1-c) + y*s], [y*x*(1-c) + z*s, c + y*y*(1-c), y*z*(1-c) - x*s], [z*x*(1-c) - y*s, z*y*(1-c) + x*s, c + z*z*(1-c)]])
def between(a, b): a = a / np.linalg.norm(a); b = b / np.linalg.norm(b); c = np.cross(a, b); n = np.linalg.norm(c); return np.eye(3) if n < 1e-9 else rot(c / n, np.arctan2(n, a @ b))
def islands(F, n):
    from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
    i = np.r_[F[:, 0], F[:, 1], F[:, 2]]; j = np.r_[F[:, 1], F[:, 2], F[:, 3]]; return connected_components(coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n)), directed=False)[1]
def garment(name, V, W):
    """a MakeHuman garment (.mhclo: each point hangs on three points of the body), fitted to this body, with the body's weights"""
    p = SRC + "/deb/x/usr/share/makehuman/data/" + name; Z = np.load(p + ".npz", allow_pickle=True); L = open(p + ".mhclo").read().split("\n"); sc = np.ones(3); A = []; on = False
    for l in L:
        a = l.split()
        if not a: continue
        if a[0][1:] == "_scale": k = "xyz".index(a[0][0]); ax = {0: 1, 1: 2, 2: 0}[k]; sc[k] = abs(V[int(a[1]), ax] - V[int(a[2]), ax]) * 10 / float(a[3])
        elif a[0] == "verts": on = True
        elif on and a[0].isdigit(): A.append(a)
        elif on: on = False
    P = np.zeros((len(A), 3)); Q = np.zeros((len(A), W.shape[1]))
    for i, a in enumerate(A):
        if len(a) == 1: P[i] = V[int(a[0])]; Q[i] = W[int(a[0])]; continue
        n = [int(x) for x in a[:3]]; b = np.array([float(x) for x in a[3:6]]); d = np.array([float(x) for x in a[6:9]]) * sc * .1; P[i] = b @ V[n] + d[[2, 0, 1]]; Q[i] = np.clip(b, 0, None) @ W[n]
    Q /= Q.sum(1, keepdims=True) + 1e-12; return P, Q, Z["fvert"].astype("i4"), Z["texco"], Z["fuvs"].astype("i4")
def main():
    V0, F, FT, T, gf, G = load(); body = np.array(G["body"])
    tall = lambda V: (V[body, 1].max() - V[body, 1].min()) * .1
    lo, hi = -1., 1.
    for _ in range(9):
        h = (lo + hi) / 2; V = shape(V0.copy(), h); lo, hi = (h, hi) if tall(V) < HEIGHT else (lo, h)
    V = np.c_[V[:, 2], V[:, 0], V[:, 1]] * .1                      # MakeHuman: decimetres, y up, z forward, x to his left
    J = {k[6:]: V[i].mean(0) for k, i in G.items() if k.startswith("joint-")}
    # ---- weights
    w = json.load(open(D + "rigs/standard/weights.default.json"))["weights"]; names = ["pelvis", "spine", "chest", "neck", "head"]
    for s in ".L", ".R": names += [k + s for k in ("clavicle", "upperarm", "forearm", "forearm_twist", "hand", "thigh", "shin", "foot", "toes")] + [f"{f}{i}{s}" for f in FING.values() for i in (1, 2, 3)]
    W = np.zeros((len(V), len(names)))
    for b, q in w.items():
        i = names.index(ours(b))
        for v, x in q: W[v, i] += x
    n = W.sum(1); print("vertices of the body without weight:", int((n[body] < 1e-6).sum())); W[n > 0] /= n[n > 0, None]; W[n == 0, names.index("head")] = 1
    # ---- stand him straight: thighs and shins upright below the hips, then feet flat
    j = lambda s, k: J[f"{s}-{k}"]
    def turn(R, c, bones):
        nonlocal V
        a = W[:, [names.index(b) for b in bones]].sum(1)[:, None]; V = V + a * ((V - c) @ R.T + c - V); return lambda p: (p - c) @ R.T + c
    legs = lambda s: [b + s for b in ("thigh", "shin", "foot", "toes")]
    for s, S, sg in (("l", ".L", 1), ("r", ".R", -1)):
        hip, knee, ank = j(s, "upper-leg"), j(s, "knee"), j(s, "ankle"); L = np.linalg.norm(knee - hip)
        dy = -sg * .028; goal = np.array([.012, dy, -np.sqrt(L*L - dy*dy - .012**2)])               # knees a little inside the hips
        f = turn(between(knee - hip, goal), hip, legs(S)); keys = [k for k in J if k.startswith(s + "-") and any(q in k for q in ("knee", "ankle", "foot", "toe"))]
        for k in keys: J[k] = f(J[k])
        knee, ank = j(s, "knee"), j(s, "ankle"); f = turn(between(ank - knee, np.array([-.022, 0, -1.])), knee, legs(S)[1:])
        for k in keys:
            if "knee" not in k: J[k] = f(J[k])
        toe = j(s, "foot-1") - j(s, "ankle"); yaw = np.arctan2(toe[1], toe[0]); f = turn(rot((0, 0, 1), sg * .10 - yaw), j(s, "ankle"), legs(S)[2:])
        for k in keys:
            if "foot" in k or "toe" in k: J[k] = f(J[k])
        ft = np.where(W[:, names.index("foot" + S)] + W[:, names.index("toes" + S)] > .9)[0]; ft = ft[ft < len(body)]; q = V[ft]; heel = q[q[:, 0] < q[:, 0].min() + .05]; ball = q[np.abs(q[:, 0] - np.quantile(q[:, 0], .72)) < .02]
        a = np.arctan2(ball[:, 2].min() - heel[:, 2].min(), ball[:, 0].mean() - heel[:, 0].mean()); f = turn(rot((0, 1, 0), a), j(s, "ankle"), legs(S)[2:])
        for k in keys:
            if "foot" in k or "toe" in k: J[k] = f(J[k])
    # ---- place him: the right knee on the leg's knee axis; the left sole at the thickness of the boot
    d = np.array([0., 0., 0.]) - np.array([j("r", "knee")[0], j("r", "knee")[1], 0]); ft = np.where(W[:, names.index("foot.L")] > .5)[0]; ft = ft[ft < len(body)]; d[2] = SOLE - V[ft, 2].min()
    V += d; J = {k: p + d for k, p in J.items()}; print("height standing in boots %.3f, left knee z %.3f, right hip z %.3f" % (V[body, 2].max(), J["l-knee"][2], J["r-upper-leg"][2]))
    keep = {k: [i for i, q in enumerate(gf) if q == k] for k in ("body", "helper-l-eye", "helper-r-eye", "helper-l-eyelashes-1", "helper-l-eyelashes-2", "helper-r-eyelashes-1", "helper-r-eyelashes-2")}
    out = dict(V=V.astype("f4"), T=T.astype("f4"), W=W.astype("f4"), names=np.array(names), jn=np.array(list(J)), jp=np.array(list(J.values()), "f4"), nbody=len(body))
    for k, i in keep.items(): out["F_" + k] = np.array([F[q] for q in i], "i4"); out["U_" + k] = np.array([FT[q] for q in i], "i4")
    for key, name, box in (("eye", "eyes/high-poly/high-poly", None), ("lash", "eyelashes/eyelashes01/eyelashes01", None), ("shirt", "clothes/male_casualsuit06/male_casualsuit06", "shirt")):
        v, w1, f, uv, fu = garment(name, V, W); keepf = np.ones(len(f), bool)
        if box: isl = islands(f, len(v)); n = np.bincount(isl); keepf = n[isl[f[:, 0]]] == n.max()                      # the suit is a T-shirt and jeans: keep the T-shirt
        ids, inv = np.unique(f[keepf], return_inverse=True); out.update({key + "_V": v[ids].astype("f4"), key + "_W": w1[ids].astype("f4"), key + "_F": inv.reshape(-1, 4).astype("i4"), key + "_T": uv.astype("f4"), key + "_U": fu[keepf].astype("i4")})
    os.makedirs(HERE + "/src", exist_ok=True); np.savez_compressed(HERE + "/src/body.npz", **out)
    for k in ("r-upper-leg", "r-knee", "l-knee", "l-ankle", "pelvis", "l-shoulder", "l-elbow", "l-hand", "neck", "head"): print(k, J[k].round(3))
if __name__ == "__main__": main()
