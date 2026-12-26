"""THE PERSON in Blender. See README.md for how to use it, rig.py for the angles, cloth.py for the shorts and the shirt.
    import person; P = person.add(); M = P.pose(person.WALK["mid_stance"]); P.drape()
Everything is made here from person/src (the shape of the body, textures, a scanned boot and cap) in a few seconds; there is no .blend to keep."""
import os, sys, numpy as np, bpy
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import rig; from rig import WALK, ANGLES
SRC = HERE + "/src/"; OUT = os.path.abspath(os.environ["PERSON_OUT"]) if os.environ.get("PERSON_OUT") else os.path.expanduser("~/person_out")
SHOW = np.diag([1., -1., 1., 1.]); SHOW[2, 3] = -rig.LIFT          # he wears it on his LEFT, and the world of a picture is the leg's own coordinates, with the floor at z = FLOOR_Z. Shape, cloth and angles are worked out for the other side with the floor at 0 and turned over when shown: in all names of joints and bones here, R is the side of the machine
def shown(M): return SHOW @ np.asarray(M, float) @ np.linalg.inv(SHOW)      # the movement of a bone as it is shown
def out(p): return SHOW[:3, :3] @ np.asarray(p, float) + SHOW[:3, 3]        # a place as it is shown
def turned(ob): ob.scale.y = -1; ob.location.z = -rig.LIFT; return ob
CUT_Z = .80 + rig.LIFT                                         # his thigh ends here, inside the socket
def quats(M):                                                  # dual quaternions of rigid 4x4 (n,4,4)
    m = M[:, :3, :3]; q = np.zeros((len(M), 4)); t = np.trace(m, axis1=1, axis2=2)
    for i in range(len(M)):
        a = m[i]; k = int(np.argmax([t[i], a[0, 0], a[1, 1], a[2, 2]]))
        if k == 0: s = 2 * np.sqrt(1 + t[i]); q[i] = [s / 4, (a[2, 1] - a[1, 2]) / s, (a[0, 2] - a[2, 0]) / s, (a[1, 0] - a[0, 1]) / s]
        else:
            x = k - 1; y = (x + 1) % 3; z = (x + 2) % 3; s = 2 * np.sqrt(max(1e-12, 1 + a[x, x] - a[y, y] - a[z, z])); q[i, 0] = (a[z, y] - a[y, z]) / s; q[i, 1 + x] = s / 4; q[i, 1 + y] = (a[y, x] + a[x, y]) / s; q[i, 1 + z] = (a[z, x] + a[x, z]) / s
    q /= np.linalg.norm(q, axis=1, keepdims=True); tq = np.c_[np.zeros(len(M)), M[:, :3, 3]]; return q, .5 * qmul(tq, q)
def qmul(a, b):
    w, x, y, z = a.T; W, X, Y, Z = b.T; return np.stack([w*W - x*X - y*Y - z*Z, w*X + x*W + y*Z - z*Y, w*Y - x*Z + y*W + z*X, w*Z + x*Y - y*X + z*W], 1)
def skin(V, W, M):
    """moves points with the bones, keeping the thickness of bent joints (dual quaternions). M: (bones,4,4)"""
    q, d = quats(M); ref = q[np.argmax(W, 1)]; s = np.sign(ref @ q.T); s[s == 0] = 1; w = W * s; Q = w @ q; D = w @ d; n = np.linalg.norm(Q, axis=1, keepdims=True); Q /= n; D /= n
    v = Q[:, 1:]; c = 2 * np.cross(v, np.cross(v, V) + Q[:, :1] * V); t = 2 * (Q[:, :1] * D[:, 1:] - D[:, :1] * v + np.cross(v, D[:, 1:])); return V + c + t
def mesh(name, V, F, uv=None, mats=(), mi=None, smooth=True):
    """F: list of arrays, each (n,k); uv: matching list of (n,k,2)"""
    F = [np.asarray(f, "i4") for f in (F if isinstance(F, list) else [F]) if len(f)]; me = bpy.data.meshes.new(name); me.vertices.add(len(V)); me.vertices.foreach_set("co", np.asarray(V, "f4").ravel()); n = sum(f.size for f in F); me.loops.add(n); me.loops.foreach_set("vertex_index", np.concatenate([f.ravel() for f in F]))
    tot = np.concatenate([np.full(len(f), f.shape[1], "i4") for f in F]); me.polygons.add(len(tot)); me.polygons.foreach_set("loop_start", np.r_[0, np.cumsum(tot)[:-1]].astype("i4")); me.polygons.foreach_set("loop_total", tot)
    if uv is not None: u = uv if isinstance(uv, list) else [uv]; l = me.uv_layers.new(name="uv"); l.data.foreach_set("uv", np.concatenate([np.asarray(a, "f4").reshape(-1, 2) for a in u]).ravel())
    for m in mats: me.materials.append(m)
    if mi is not None: me.polygons.foreach_set("material_index", np.asarray(mi, "i4"))
    me.update(); me.polygons.foreach_set("use_smooth", np.full(len(tot), smooth, bool)); me.validate(); return me
def place(ob, V): ob.data.vertices.foreach_set("co", np.asarray(V, "f4").ravel()); ob.data.update()
class Person:
    def __init__(s, coll="PERSON", quality="high"):
        import look; s.look = look
        s.col = bpy.data.collections.new(coll); bpy.context.scene.collection.children.link(s.col); Z = np.load(SRC + "body.npz"); s.Z = {k: Z[k] for k in Z.files}; Z = s.Z; s.names = [str(n) for n in Z["names"]]
        s.J = dict(zip([str(x) for x in Z["jn"]], Z["jp"].astype("f8"))); s.H, s.C = rig.constants(s.J); s.parts = {}                                 # name -> object, rest points, weights
        V = Z["V"].astype("f8"); W = Z["W"].astype("f8"); W[W < .004] = 0; W /= W.sum(1, keepdims=True); nb = int(Z["nbody"]); s.V, s.W = V[:nb], W[:nb]
        F, U = Z["F_body"], Z["U_body"]; right = s.W[:, [s.names.index(b + ".R") for b in ("thigh", "shin", "foot", "toes")]].sum(1); s.V = stump(s.V, right); gone = (right > .5) & (s.V[:, 2] < CUT_Z); keep = ~gone[F].any(1); foot = s.W[:, [s.names.index(b) for b in ("foot.L", "toes.L", "shin.L")]].sum(1) > .5; keep &= ~(foot & (s.V[:, 2] < .250))[F].all(1)
        s.F, s.U = F[keep], Z["T"][U[keep]]; arm = s.W[:, [i for i, b in enumerate(s.names) if b.startswith(("upperarm", "forearm", "hand") + rig.FING)]].sum(1); under = (s.V[:, 2] > .80) & (s.V[:, 2] < 1.385) & (arm < .35) & ~((s.V[:, 2] > 1.0) & (s.V[:, 2] < 1.11)); import wear; cap = wear.cap(s); under |= wear.covered(s, cap[0], cap[2]); under |= (s.V[:, 2] < .254) & (s.W[:, [s.names.index(b) for b in ("shin.L", "foot.L", "toes.L")]].sum(1) > .5); f = s.shown = ~under[s.F].all(1); s.drawn = s.blunted(); s.solid("skin", s.drawn, s.W, s.F[f], s.U[f], [look.skin(s.H["shin.L"], kneecap(), s.H), look.nail(), look.nail(True)], sub=3 if quality == "high" else 2, mi=wear.nails(Z, Z["V"][:nb].astype("f8"))[keep][f])       # no skin is made under the clothes; cloth.py falls on the whole shape
        s.solid("eyes", Z["eye_V"], Z["eye_W"], *wear.eyeballs(Z), look.eyes(), sub=1); s.solid("lashes", Z["lash_V"], Z["lash_W"], Z["lash_F"], Z["lash_T"][Z["lash_U"]], look.lashes())
        V, W, F, U = wear.boot(s); rig.SOLES["L"] = wear.sole(V, s.H); s.solid("boot", V, W, F, U, look.leather()); V, W, F, U = wear.sock(s); s.solid("sock", V, W, F, U, look.wool()); V, W, F, U, k = cap; c = look.capcloth(); pl = look.plain("plastic", (.02, .02, .021), .45); s.solid("cap", V, W, F, U, [c, look.plain("eyelet", (.05, .055, .06), .5), c, pl, pl, c, c], mi=k)
        for n, v in s.marks().items(): at = s.parts["skin"][0].data.attributes.new(n, "FLOAT", "POINT"); at.data.foreach_set("value", v.astype("f4"))
        s.hairs = wear.grow(s); s.mats = dict(beard=look.hair("beard", .78, .35, .35, .22), hair=look.hair("hair", .80, .30, .30, .25), brow=look.hair("brow", .82, .3, .35, .06), legs=look.hair("legs", .76, .45, .35), arm=look.hair("arm", .68, .5, .35), hand=look.hair("hand", .66, .5, .35)); s.worn = {}; s.angles = {}; s.M = rig.solve({}, s.H, s.C)
    def hair_back(s, q):
        """where hair grows on the back of a hand: the outer half, and the first link of each finger"""
        import relief, wear; o, R = relief.frame(s.H, q); w = lambda b: s.W[:, s.names.index(b + q)]; p = (s.V - o) @ R.T * 1000; d = wear.normals(s.V, s.F) @ R[2]; return wear.smooth(d, .2, .6) * (w("hand") * wear.smooth(p[:, 0], 14, -14) * wear.smooth(p[:, 1], 96, 60) + .7 * sum(w(f + "1") for f in rig.FING[1:]))
    def marks(s):
        """where the skin is redder, creased, veined, and shadowed by a beard: 0 to 1 at each point"""
        import wear; from wear import smooth as sm
        V, W, H, J = s.V, s.W, s.H, s.J; w = lambda *b: W[:, [s.names.index(x) for x in b]].sum(1); x, y, z = V.T; near = lambda c, r: np.exp(-((V - c) ** 2).sum(1) / r ** 2); kn = H["shin.L"] + [.045, 0, .012]; red = .9 * near(kn, .045) + .5 * near(kn - [0, 0, .06], .03); crease = .75 * near(kn + [0, 0, .012], .036) + .55 * near(H["shin.L"] - [.05, 0, 0], .030)
        for q in ".L", ".R": fg = w(*[f"{f}{i}{q}" for f in rig.FING for i in (1, 2, 3)]); red += .40 * fg + .15 * w("hand" + q) + .6 * near(H["forearm" + q] - [.03, 0, 0], .03); crease += .5 * near(H["forearm" + q] - [.03, 0, 0], .03)
        ez, ex = J["l-eye"][2], J["l-eye"][0]; ym = (J["l-eye"][1] + J["r-eye"][1]) / 2; hd = w("head"); red += .8 * near(np.array([ex + .035, ym, ez - .038]), .022) + sum(.45 * near(np.array([ex - .002, ym + k * .043, ez - .040]), .026) + .7 * near(np.array([ex - .10, ym + k * .078, ez - .01]), .030) for k in (1, -1)) + .35 * w("neck") * (x > J["neck"][0]); crease += .25 * w("neck"); tan = np.clip(w("forearm.L", "forearm.R", "forearm_twist.L", "forearm_twist.R", "hand.L", "hand.R") + .55 * w("shin.L", "thigh.L") * sm(z, .27, .36) * sm(z, .84, .74), 0, 1); dusty = np.clip(1.1 * near(kn - [0, 0, .01], .055) + .5 * w("forearm.L", "forearm.R", "forearm_twist.L", "forearm_twist.R") + .8 * w("hand.L", "hand.R") + .45 * w("shin.L") * sm(z, .50, .34), 0, 1); stub = hd * sm(z, ez - .030, ez - .060) * sm(x, ex - .10, ex - .07)
        import relief; hu, hv, hd, hm = np.zeros((4, len(V))); N = wear.normals(V, s.F)              # where each point lies on the pictures of the hands (relief.py), whether it is back or palm, and how much of them it takes
        for k, q in enumerate((".L", ".R")): o, R = relief.frame(H, q); own = w(*[b + q for b in ("forearm", "forearm_twist", "hand")] + [f"{f}{i}{q}" for f in rig.FING for i in (1, 2, 3)]); i = own > .02; p = (V[i] - o) @ R.T * 1000; hu[i] = ((p[:, 0] - relief.HX[0]) / np.ptp(relief.HX) + k) / 2; hv[i] = (p[:, 1] - relief.HY[0]) / np.ptp(relief.HY); hd[i] = sm(N[i] @ R[2], -.30, .30); hm[i] = own[i] * sm(p[:, 1], -178, -130)
        return {k: np.clip(v, 0, 1) for k, v in dict(red=red, crease=crease, stubble=stub, tan=tan, dusty=dusty, hu=hu, hv=hv, hd=hd, hm=hm, lm=w("shin.L", "foot.L") + w("thigh.L") * sm(z, .80, .74)).items()}
    def blunted(s):
        """the skin as it is drawn: MakeHuman's fingers run out to a point, a working man's end broad. Only drawn: the cloth and the hash of the cloth know the old fingers"""
        import relief; V = s.V.copy()
        for q in ".L", ".R":
            o, R = relief.frame(s.H, q); w = s.W[:, [i for i, b in enumerate(s.names) if b.endswith(q) and b.startswith(("hand",) + rig.FING)]].sum(1); p = (V - o) @ R.T; t = w * np.clip(p[:, 1] / .04, 0, 1); p[:, 0] *= 1 - .065 * t; p[:, 2] *= 1 - .05 * t; V = np.where(w[:, None] > .02, o + p @ R, V)      # and his hands looked too broad beside photographs; by eye, not measured
            for f in rig.FING:
                w = s.W[:, [s.names.index(f"{f}{i}{q}") for i in (1, 2, 3)]].sum(1); own = w > .5; a, b = s.H[f"{f}2{q}"], s.H[f"{f}3{q}"]; e = V[own][np.argmax((V[own] - b) @ (b - a))]; pt = np.array([a, b, e]); d = [pt[1] - pt[0], pt[2] - pt[1]]; L = [np.linalg.norm(x) for x in d]
                for k in (0, 1):
                    u = d[k] / L[k]; t = (V - pt[k]) @ u / L[k]; m = own & (t > 0) & ((t <= 1) if k == 0 else (t < 2)); r = V[m] - pt[k] - np.outer(t[m] * L[k], u); g = .05 * t[m] if k == 0 else .05 + .21 * np.sin(np.clip(t[m], 0, 1) * np.pi * .62) ** 1.3; V[m] += r * (g * w[m])[:, None]
                    if k: n = np.where(m)[0]; x = np.clip((t[m] - .70) / .30, 0, 1.2); V[n] += u * (L[k] * .30 * (x * (1.7 - .7 * x) * .90 - x) * w[m] * (x > 0))[:, None] + r * (.16 * np.clip(x, 0, 1) * w[m])[:, None]      # and round, not pointed
        return V
    def solid(s, name, V, W, F, uv, mat, sub=0, mi=None):
        ob = bpy.data.objects.new("person_" + name, mesh("person_" + name, V, F, uv, mat if isinstance(mat, (list, tuple)) else [mat], mi)); turned(ob); s.col.objects.link(ob); s.parts[name] = (ob, np.asarray(V, "f8"), np.asarray(W, "f8"))
        at = ob.data.attributes.new("rest", "FLOAT_VECTOR", "POINT"); at.data.foreach_set("vector", np.asarray(V, "f4").ravel())
        if sub: m = ob.modifiers.new("smooth", "SUBSURF"); m.levels = 1; m.render_levels = sub
        return ob
    def settled(s, a):
        """the front of the boot lies on the ground when the heel has left it: the toes are let down until the tread carries, not only the ball. Decided when drawn, the cloth does not depend on it"""
        if "stand" in a: return a
        ob, V, W = s.parts["boot"]; lo = V[:, 2] < .05; V, W = V[lo], W[lo]; toe = W[:, s.names.index("toes.L")] > .5; b = float(a.get("toes_L", 0.)); f = lambda t: skin(V, W, np.stack([rig.solve(a | dict(toes_L=t), s.H, s.C)[q] for q in s.names]))[:, 2]; z = f(b)
        if b < 2 or z.min() > .004 or z[V[:, 0] < V[:, 0].min() + .05].min() < .012: return a
        l, h = b - 22., b
        for _ in range(9): m = (l + h) / 2; l, h = (m, h) if f(m)[toe].min() < -.0007 else (l, m)
        return a | dict(toes_L=h)
    def pose(s, a, dress=True):
        a = s.settled(a); s.angles = dict(a); s.M = rig.solve(a, s.H, s.C); M = np.stack([s.M[b] for b in s.names]); s.angles |= {k: v for k, v in s.M.get("changed", {}).items()}
        for n, (ob, V, W) in s.parts.items(): place(ob, skin(V, W, M))
        s.strands(M); import cloth; s.dress(cloth.quick(s)) if dress else None; return dict(thigh=shown(s.M["thigh.R"]), shank=shown(s.M["shin.R"]), foot=shown(s.M["foot.R"]), angles={k: float(s.angles.get(k, 0)) for k in ANGLES})
    def drape(s):
        """cloth for this pose"""
        import cloth; s.dress(cloth.drape(s))
    def film(s, poses, fps=60, name=None):
        """cloth for a whole movement (minutes, once); then s.at(film, i) shows picture i"""
        import cloth; return cloth.film(s, poses, fps, name=name)
    def at(s, film, i):
        import cloth; a, D = cloth.picture(s, film, i); a.pop("travel", None); M = s.pose(a, dress=False); s.dress(D); return M
    def dress(s, D):
        import cloth, trim, wear
        body = wear.tree(skin(s.V, s.W, np.stack([s.M[b] for b in s.names])), s.F); D = dict(cloth.neckline(D, body)); D["shorts"] = cloth.creased(D); pocket = [cloth.sewn(D, h) for h in (0, 1)]; pocket = [(cloth.tucked(D, V), F, U) for V, F, U in pocket]; D["shorts"] = cloth.tucked(D, D["shorts"])
        if "shorts" not in s.worn:
            sg = cloth.key(s, "sheet") + str(os.path.getmtime(trim.__file__))
            if not (os.path.exists(OUT + "/sheet.txt") and open(OUT + "/sheet.txt").read() == sg): trim.save(trim.shorts(D["shorts_idx"], D["shorts_cut"], cloth.SHEET, 4096 / cloth.SHEET, cloth.shorts_faces), OUT + "/shorts"); trim.save(trim.pocket(cloth.PW, cloth.PH, cloth.PF, 5000), OUT + "/pocket"); open(OUT + "/sheet.txt", "w").write(sg)
            F, U, _ = cloth.shorts_faces(D["shorts_idx"], D["shorts_cut"]); s.garment("shorts", D["shorts"], F, U, s.look.canvas(), .0011); m2 = s.look.canvas("pocket_h.png", "pocket_c.png", (cloth.PW, cloth.PH + cloth.PF), name="canvas_pocket"); jer = s.look.jersey(); rib = s.look.jersey(rib=True)
            for h in (0, 1): s.garment("pocket%d" % h, *pocket[h], m2, .0012)
            s.garment("shirt", D["shirt"], D["shirt_F"], D["shirt_uv"], jer, .0009); [s.worn["shirt"].data.attributes.new(k, "FLOAT", "POINT").data.foreach_set("value", (D["shirt_" + k] if k == "along" else np.clip(D["shirt_" + k], -.06, .06)).astype("f4")) for k in ("edge", "along", "arm", "top")]; V, F, U = cloth.collar(D, body); s.garment("collar", V, F, U, rib, .0008)
        else: place(s.worn["shorts"], D["shorts"]); place(s.worn["shirt"], D["shirt"]); place(s.worn["collar"], cloth.collar(D, body)[0]); [place(s.worn["pocket%d" % h], pocket[h][0]) for h in (0, 1)]
    def garment(s, name, X, F, U, mat, thick):
        ob = bpy.data.objects.new("person_" + name, mesh("person_" + name, X, F, U, [mat])); turned(ob); s.col.objects.link(ob); s.worn[name] = ob; at = ob.data.attributes.new("rest", "FLOAT_VECTOR", "POINT"); at.data.foreach_set("vector", np.asarray(X, "f4").ravel()); m = ob.modifiers.new("smooth", "SUBSURF"); m.levels = 0; m.render_levels = 1; m = ob.modifiers.new("thick", "SOLIDIFY"); m.thickness = thick; m.offset = 1.
    def strands(s, M):
        """hair stands on the skin where it is now"""
        for name, T, b, C, r in s.hairs:
            w = np.einsum("ij,ijk->ik", b, s.W[T]); n, k = C.shape[:2]; X = skin(C.reshape(-1, 3), np.repeat(w, k, 0), M)
            if name not in s.worn:
                cu = bpy.data.hair_curves.new("person_" + name); cu.add_curves([k] * n); ob = bpy.data.objects.new("person_" + name, cu); turned(ob); s.col.objects.link(ob); s.worn[name] = ob; cu.materials.append(s.mats[name.split(".")[0]]); q = cu.attributes.get("radius") or cu.attributes.new("radius", "FLOAT", "POINT"); q.data.foreach_set("value", np.tile(r * np.interp(np.linspace(0, 1, k), [0, .6, 1], [1, .85, .15]), n).astype("f4"))
            s.worn[name].data.attributes["position"].data.foreach_set("vector", X.astype("f4").ravel()); s.worn[name].data.update_tag()
LIMB = np.array([[.780, .0046, .0684, .061], [.800, .0039, .0703, .063], [.820, .0027, .0729, .0645], [.850, .0025, .074, .067]]); LIMB[:, 0] += rig.LIFT      # the skin inside liner and inner socket: z, middle x, half depth, half width (computed on the solids by the socket's owner)
def kneecap(n=512):
    """MakeHuman's knee is a smooth tube, its points 2 cm apart: too coarse for a kneecap. So the shape is a map, 20 cm wide and 28 high, laid on the refined skin when it is drawn (look.skin). In front: kneecap, the hollows beside it, tendon, the bump of the shin, the dip above, the drop-shaped muscle on the inner side. Behind: two tendons, the hollow between them, one crease. Metres outwards -> (front, back). Only drawn: the cloth and the angles know nothing of it. Shape by eye, after photographs"""
    z, y = np.mgrid[-.14:.14:n * 1j, -.10:.10:n * 1j]; g = lambda a, b, r, q, p=1.: np.exp(-(((y - a) / r) ** 2 + ((z - b) / q) ** 2) ** p)
    d = .0078 * g(0, .014, .024, .024, 1.8) - .0045 * (g(.037, .004, .013, .030) + g(-.037, .004, .013, .030)) - .0020 * g(0, -.021, .016, .008) + .0030 * g(0, -.034, .008, .018) + .0050 * g(0, -.058, .014, .014) - .0030 * g(0, .054, .028, .016) + .0042 * g(-.034, .066, .018, .026) + .0028 * g(.036, .086, .018, .034)
    b = .0042 * (g(.034, .030, .008, .050) + g(-.034, .030, .008, .050)) - .0045 * g(0, .012, .022, .034) - .0014 * np.exp(-((z - .002 - .10 * y) / .0018) ** 2 - (y / .035) ** 4)
    return d, b
def stump(V, right):
    """inside the socket the thigh has the liner's inner shape; over the liner's edge (lowest at front and back, highest outside) it swells out softly to its own size"""
    V = V.copy(); z = V[:, 2]; cx, a, b = [np.interp(z, LIMB[:, 0], LIMB[:, i]) for i in (1, 2, 3)]; x, y = V[:, 0] - cx, V[:, 1]; r = np.hypot(x, y) + 1e-9; c, s = x / r, y / r; edge = .825 + rig.LIFT + .028 * np.maximum(0, -s) ** 2
    f = np.clip((edge + .085 - z) / .080, 0, 1); f = right * f * f * (3 - 2 * f); R = a * b / np.hypot(b * c, a * s) + .0035 * np.exp(-((z - edge - .014) / .010) ** 2); k = (right > .3) & (z < .97); d = (f * (R - r))[k]; V[k, 0] += d * c[k]; V[k, 1] += d * s[k]; return V
def add(quality="high", **k):
    return Person(quality=quality, **k)
