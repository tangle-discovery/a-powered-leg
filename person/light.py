"""THE LIGHT MAN: the same person as one skinned GLB for the page.   blender -b -P person/light.py        writes person/person.glb
He is taken from the high version standing still with his clothes fallen, thinned, his procedural colours baked into pictures, and written with the same bones. Every bone rests unturned, so a joint angle is a rotation of its node and nothing else (person.mjs)."""
import sys, os, json, struct, io, numpy as np, bpy
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import person, cloth, rig, wear
SPP = 3
def thin(V, F, T, W, ratio):
    """fewer triangles (Blender's collapse, seams of the picture kept), weights taken from the nearest old point"""
    from mathutils.kdtree import KDTree
    ob = bpy.data.objects.new("thin", person.mesh("thin", V, F, T)); bpy.context.scene.collection.objects.link(ob); m = ob.modifiers.new("d", "DECIMATE"); m.ratio = ratio; m.delimit = {"UV"}; me = bpy.data.meshes.new_from_object(ob.evaluated_get(bpy.context.evaluated_depsgraph_get())); me.calc_loop_triangles(); v = np.zeros(len(me.vertices) * 3); me.vertices.foreach_get("co", v); v = v.reshape(-1, 3); t = np.zeros(len(me.loop_triangles) * 3, int); me.loop_triangles.foreach_get("loops", t); l = np.zeros(len(me.loops), int); me.loops.foreach_get("vertex_index", l); u = np.zeros(len(me.loops) * 2); me.uv_layers[0].data.foreach_get("uv", u); u = u.reshape(-1, 2); t = t.reshape(-1, 3); bpy.data.objects.remove(ob)
    k = KDTree(len(V)); [k.insert(p, i) for i, p in enumerate(V)]; k.balance(); return v, l[t], u[t], W[[k.find(p)[1] for p in v]]
def tris(F, U): return (F, U) if F.shape[1] == 3 else (np.concatenate([F[:, [0, 1, 2]], F[:, [0, 2, 3]]]), np.concatenate([U[:, [0, 1, 2]], U[:, [0, 2, 3]]]))
def weld(V, N, F, U, W):
    """one point for each pair of place and place on the picture"""
    k = np.c_[F.ravel(), np.round(U.reshape(-1, 2) * 16384)].astype("i8"); u, i, inv = np.unique(k, axis=0, return_index=True, return_inverse=True); f = F.ravel()[i]; return V[f], N[f], U.reshape(-1, 2)[i], W[f], inv.ravel().reshape(-1, 3)
def smooth_normals(V, F):
    q = np.unique(np.round(V, 6), axis=0, return_inverse=True)[1].ravel(); n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]]); N = np.stack([sum(np.bincount(q[F[:, k]], n[:, j], q.max() + 1) for k in range(3)) for j in range(3)], 1)[q]; return N / (np.linalg.norm(N, axis=1, keepdims=True) + 1e-12)
def bare(D, q):
    """is a place q on the shorts to be seen, or well hidden under the shirt (more than 4 cm above its hem on that side)? Hidden cloth is left out: it could only come through"""
    S = D["shirt"]; S = S[S[:, 2] < 1.0]; c = D["shorts"][:, :2].mean(0); an = lambda x: np.arctan2(x[:, 1] - c[1], x[:, 0] - c[0]); b = np.linspace(-np.pi, np.pi, 73); a = an(S); lo = np.array([S[np.abs(np.angle(np.exp(1j * (a - t)))) < .12, 2].min() for t in b]); return q[:, 2] < np.interp(an(q), b, lo) + .040
def own_thigh(P, D):
    """weights of the shorts with each leg following its own thigh below the crotch. The nearest skin at the inner side may belong to the other thigh: solved cloth does not mind, cloth that only follows bones is then left behind and the thigh comes through"""
    W = D["shorts_W"].astype("f8"); ix = D["shorts_idx"]; X = D["shorts_cut"]; both = np.intersect1d(ix[0], ix[1]); zc = X[both, 2].min(); out = W.copy()
    for h, (own, other) in enumerate((("thigh.L", "thigh.R"), ("thigh.R", "thigh.L"))):
        i = np.setdiff1d(ix[h], both); a, b = P.names.index(own), P.names.index(other); t = np.clip((zc + .005 - X[i, 2]) / .025, 0, 1); d = W[i, b] * t; out[i, b] -= d; out[i, a] += d
    return out
def below(P, D):
    """the shirt's lower part takes the movement of the shorts it hangs on, smoothed over the middle, and lies a little further out -> weights, places"""
    S = D["shirt"].astype("f8"); W = D["shirt_W"].astype("f8"); w = cloth.near_weights(S, D["shorts"], D["shorts_W"]); nb = cloth.neighbours(D["shirt_F"], len(S))
    for _ in range(80): w = .5 * w + .5 * (nb @ w)
    arm = W[:, [i for i, b in enumerate(P.names) if b.startswith(("upperarm", "forearm"))]].sum(1); t = np.clip((1.0 - S[:, 2]) / .12, 0, 1); t = (t * t * (3 - 2 * t) * np.clip(1 - 3 * arm, 0, 1))[:, None]; N = smooth_normals(S, tris(D["shirt_F"], np.zeros(D["shirt_F"].shape + (2,)))[0]); return (1 - t) * W + t * w, S + .006 * t * N
def hidden(P, D, T):
    """skin that is always covered by shirt or sock is left out, not only laid under them: the light cloth is coarse and follows the bones alone, and skin close under it breaks through as he walks -> which points, and how far the skin next to the edge of the sock draws back (metres)"""
    from mathutils.kdtree import KDTree
    S = D["shirt"]; k = KDTree(len(S)); [k.insert(x, i) for i, x in enumerate(S)]; k.balance(); V = person.skin(P.V, P.W, T); C = S[D["shirt_neck"]]; far = np.array([[*k.find(v)[1:]] for v in V]); e = D["shirt_edge"][far[:, 0].astype(int)]
    neck = np.array([np.linalg.norm(C - v, axis=1).min() for v in V]); shirt = (far[:, 1] < np.where(V[:, 2] < 1.2, .09, .035)) & (e > .060) & (neck > .045) & (V[:, 2] > .95); am = lambda W: W[:, [i for i, b in enumerate(P.names) if b.startswith(("upperarm", "forearm", "hand", "thumb", "index", "middle", "ring", "little"))]].sum(1); arm = am(P.W) > .2; top = np.minimum(*[np.linalg.norm(P.V - P.H[b], axis=1) for b in ("upperarm.L", "upperarm.R")]) < .13; shirt &= ~arm | top | ((am(D["shirt_W"])[far[:, 0].astype(int)] > .5) & (far[:, 1] < .035) & (P.W[:, [P.names.index("hand.L"), P.names.index("hand.R")]].sum(1) < .01))      # the bare arm hangs close to the shirt: only what is in the sleeve is left out
    leg = P.W[:, [P.names.index(b) for b in ("shin.L", "foot.L", "toes.L")]].sum(1) > .5; z = P.V[:, 2]; return shirt | (leg & (z < .256)), .0028 * leg * np.clip((.290 - z) / .024, 0, 1)
def bake(V, F, U, rest, mat, size, what, attrs={}, factor=1):
    """the look of a surface as a picture: "color" or "normal" """
    S = bpy.context.scene; S.render.engine = "CYCLES"; S.cycles.device = "CPU"; S.cycles.samples = SPP if what == "color" else 2; S.cycles.use_adaptive_sampling = False; S.cycles.use_denoising = False; S.render.threads_mode = "FIXED"; S.render.threads = 4; ob = bpy.data.objects.new("bake", person.mesh("bake", V, F, U, [mat])); S.collection.objects.link(ob); d = ob.data; d.attributes.new("rest", "FLOAT_VECTOR", "POINT").data.foreach_set("vector", np.asarray(rest, "f4").ravel())
    for k, v in attrs.items(): d.attributes.new(k, "FLOAT", "POINT").data.foreach_set("value", v.astype("f4"))
    d.shade_smooth(); im = bpy.data.images.new("bake", size, size, float_buffer=True, is_data=what != "color"); im.generated_color = (.5, .5, 1, 1) if what != "color" else (0, 0, 0, 1); t = mat.node_tree; n = t.nodes.new("ShaderNodeTexImage"); n.image = im; t.nodes.active = n; [o.select_set(False) for o in bpy.context.view_layer.objects]; ob.select_set(True); bpy.context.view_layer.objects.active = ob
    b = next((q for q in t.nodes if q.type == "BSDF_PRINCIPLED"), None); keep = {k: b.inputs[k].default_value for k in ("Metallic", "Subsurface Weight", "Sheen Weight")}
    for k in keep: b.inputs[k].default_value = 0
    print("  baking", mat.name, what, size, flush=True)
    if what == "color": S.render.bake.use_pass_direct = S.render.bake.use_pass_indirect = False; S.render.bake.use_pass_color = True; bpy.ops.object.bake(type="DIFFUSE", pass_filter={"COLOR"}, margin=8)
    else: bpy.ops.object.bake(type="NORMAL", margin=8)
    for k, v in keep.items(): b.inputs[k].default_value = v
    t.nodes.remove(n); a = np.zeros(size * size * 4, "f4"); im.pixels.foreach_get(a); a = a.reshape(size, size, 4)[..., :3]; bpy.data.images.remove(im); bpy.data.objects.remove(ob)
    if what == "color": a = np.where(a <= .0031308, a * 12.92, 1.055 * np.maximum(a, 1e-6) ** (1 / 2.4) - .055)
    return np.clip(a, 0, 1)
def jpg(a, q, kind="JPEG"):
    h, w = a.shape[:2]; im = bpy.data.images.new("out", w, h, alpha=a.shape[2] == 4, is_data=True); im.pixels.foreach_set(np.concatenate([a, np.ones((h, w, 1))], 2).astype("f4").ravel() if a.shape[2] == 3 else a.astype("f4").ravel()); im.file_format = kind; f = person.OUT + "/bake.tmp"; im.save(filepath=f, quality=q); d = open(f, "rb").read(); os.remove(f); bpy.data.images.remove(im); return d
def shrink(a, k): h, w = a.shape[0] // k, a.shape[1] // k; return a[:h * k, :w * k].reshape(h, k, w, k, -1).mean((1, 3))
def picture(f): im = bpy.data.images.load(f); im.colorspace_settings.name = "Non-Color"; a = np.zeros(im.size[0] * im.size[1] * 4, "f4"); im.pixels.foreach_get(a); return a.reshape(im.size[1], im.size[0], 4)
class Glb:
    def __init__(s): s.b = bytearray(); s.j = dict(asset=dict(version="2.0", generator="person/light.py", copyright="Boot: inciprocal.com, cap: vanart, both CC BY 4.0, changed. Body: MakeHuman, CC0"), scene=0, scenes=[dict(nodes=[0])], nodes=[], meshes=[], accessors=[], bufferViews=[], materials=[], textures=[], images=[], samplers=[dict(magFilter=9729, minFilter=9987, wrapS=10497, wrapT=10497)], skins=[])
    def view(s, d, target=None):
        while len(s.b) % 4: s.b.append(0)
        s.j["bufferViews"].append(dict(buffer=0, byteOffset=len(s.b), byteLength=len(d)) | (dict(target=target) if target else {})); s.b += d; return len(s.j["bufferViews"]) - 1
    def acc(s, a, kind, target=None, norm=False, box=False):
        c = {"f4": 5126, "u2": 5123, "u4": 5125, "u1": 5121, "i1": 5120, "i2": 5122}[a.dtype.str[1:]]; q = dict(bufferView=s.view(a.tobytes(), target), componentType=c, count=len(a) if kind != "SCALAR" else a.size, type=kind) | (dict(normalized=True) if norm else {}) | (dict(min=a.min(0).tolist(), max=a.max(0).tolist()) if box else {}); s.j["accessors"].append(q); return len(s.j["accessors"]) - 1
    def tex(s, d, mime="image/jpeg"): s.j["images"].append(dict(bufferView=s.view(d), mimeType=mime)); s.j["textures"].append(dict(source=len(s.j["images"]) - 1, sampler=0)); return dict(index=len(s.j["textures"]) - 1)
    def mat(s, name, color=None, normal=None, factor=(1, 1, 1, 1), rough=.9, **more): p = dict(baseColorFactor=list(factor), metallicFactor=0, roughnessFactor=rough) | (dict(baseColorTexture=color) if color else {}); s.j["materials"].append(dict(name=name, pbrMetallicRoughness=p) | (dict(normalTexture=normal) if normal else {}) | more); return len(s.j["materials"]) - 1
    def part(s, name, V, N, T, W, F, mat):
        V, N, F = V * [1, -1, 1] - [0, 0, rig.LIFT], N * [1, -1, 1], F[:, ::-1]      # he wears it on his left: everything turned over, the floor at FLOOR_Z
        o = np.argsort(-W, 1)[:, :4]; w = np.take_along_axis(W, o, 1); w /= w.sum(1, keepdims=True); q = np.floor(w * 255 + .5).astype(int); q[:, 0] += 255 - q.sum(1); o = np.where(q > 0, o, 0); T = np.c_[T[:, 0], 1 - T[:, 1]]; n = np.c_[np.round(N * 127), np.zeros(len(N))].astype("i1")
        at = dict(POSITION=s.acc(V.astype("f4"), "VEC3", 34962, box=True), NORMAL=s.acc_vec3(n), TEXCOORD_0=s.acc(T.astype("f4"), "VEC2", 34962), JOINTS_0=s.acc(o.astype("u1"), "VEC4", 34962), WEIGHTS_0=s.acc(q.astype("u1"), "VEC4", 34962, True)); ix = F.astype("u2" if len(V) < 65535 else "u4").ravel()
        s.j["meshes"].append(dict(name=name, primitives=[dict(attributes=at, indices=s.acc(ix, "SCALAR", 34963), material=mat)])); s.j["nodes"].append(dict(name=name, mesh=len(s.j["meshes"]) - 1, skin=0)); s.j["nodes"][0]["children"].append(len(s.j["nodes"]) - 1); print("  %-9s %6d points %6d triangles" % (name, len(V), len(F)))
    def acc_vec3(s, n): s.j["accessors"].append(dict(bufferView=s.view(n.tobytes(), 34962), componentType=5120, count=len(n), type="VEC3", normalized=True)); s.j["bufferViews"][-1]["byteStride"] = 4; return len(s.j["accessors"]) - 1
    def save(s, f):
        s.j["buffers"] = [dict(byteLength=len(s.b))]; j = json.dumps(s.j, separators=(",", ":")).encode(); j += b" " * (-len(j) % 4); s.b += b"\0" * (-len(s.b) % 4); s.j["buffers"][0]["byteLength"] = len(s.b); open(f, "wb").write(struct.pack("<III", 0x46546C67, 2, 28 + len(j) + len(s.b)) + struct.pack("<II", len(j), 0x4E4F534A) + j + struct.pack("<II", len(s.b), 0x004E4942) + bytes(s.b))
def main():
    P = person.add(); P.pose(person.WALK["stand"]); D = cloth.drape(P); P.dress(D); T = np.stack([P.M[b] for b in P.names]); D = cloth.neckline(D, wear.tree(person.skin(P.V, P.W, T), P.F)); D = dict(D) | dict(shorts_W=own_thigh(P, D)); g = Glb(); H = P.H; names = P.names
    g.j["nodes"].append(dict(name="person", extras=dict(lift=rig.LIFT, soles={k: [[b, *map(float, q)] for b, q in v] for k, v in rig.SOLES.items()}), rotation=[-2 ** -.5, 0, 0, 2 ** -.5], children=[1])); index = {b: i + 1 for i, b in enumerate(rig.BONES)}                     # y up for the page
    for b in rig.BONES: k = [index[c] for c in rig.BONES if rig.PARENT[c] == b]; g.j["nodes"].append(dict(name=b, translation=((H[b] - (H[rig.PARENT[b]] if rig.PARENT[b] else np.array([0, 0, rig.LIFT]))) * [1, -1, 1]).tolist()) | (dict(children=k) if k else {}))
    ib = np.tile(np.eye(4), (len(names), 1, 1)); ib[:, :3, 3] = [-H[b] * [1, -1, 1] + [0, 0, rig.LIFT] for b in names]; g.j["skins"].append(dict(joints=[index[b] for b in names], inverseBindMatrices=g.acc(ib.transpose(0, 2, 1).reshape(-1, 16).astype("f4"), "MAT4"), skeleton=1))
    def put(name, V, F, U, W, mat, N=None): F, U = tris(np.asarray(F), np.asarray(U)); g.part(name, *(lambda v, n, t, w, f: (v, n, t, w, f))(*weld(V, smooth_normals(V, F) if N is None else N, F, U, W)), mat)
    def look(V, F, U, rest, m, size, attrs={}, normal=2, q=82): c = bake(V, F, U, rest, m, size, "color", attrs); n = bake(V, F, U, rest, m, size, "normal", attrs) if normal else None; return g.tex(jpg(c, q)), (g.tex(jpg(shrink(n, normal), 80)) if normal else None)
    # skin, with the beard and the short hair painted on
    f = P.shown & ~((P.V[:, 2] > .79) & (P.V[:, 2] < 1.2) & (P.W[:, [P.names.index(b) for b in ("thigh.L", "thigh.R", "pelvis")]].sum(1) > .5))[P.F].all(1); hid, sink = hidden(P, D, T); f &= ~hid[P.F].all(1); m = P.look.skin(P.H["shin.L"], person.kneecap(), P.H); m.displacement_method = "BUMP"; mk = P.marks(); mk["stubble"] = .45 * mk["stubble"]; paint = wear.painted(P); hd = P.W[:, P.names.index("head")] > .5; back = hd & (P.V[:, 0] < P.V[hd, 0].min() + .065) & (P.V[:, 2] > P.V[hd, 2].max() - .16); paint[back] = np.maximum(paint[back], .9); c = bake(P.V, P.F[f], P.U[f], P.V, m, 2048, "color", mk); n = bake(P.V, P.F[f], P.U[f], P.V, m, 2048, "normal", mk); hc = bake(P.V, P.F[f], P.U[f], P.V, wear.paint_look(P.look), 2048, "color", dict(hair=paint)); k = hc[..., :1] * .62; c = c * (1 - k) + np.array([.115, .085, .065]) * k; lap = np.clip((P.V[:, 2] - .762) / .045, 0, 1) * (P.V[:, 2] < 1.2) * P.W[:, [P.names.index(b) for b in ("thigh.L", "pelvis")]].sum(1); Vs = P.V - (.008 * lap + sink)[:, None] * smooth_normals(P.V, tris(P.F, P.F)[0])      # under the shorts he is thinner: cloth that only follows the bones cannot get out of the way
    put("skin", Vs, P.F[f], P.U[f], P.W, g.mat("skin", g.tex(jpg(c, 84)), g.tex(jpg(shrink(n, 2), 80)), rough=.56))
    Z = P.Z; e = shrink(picture(person.SRC + "eye.jpg"), 2); put("eyes", Z["eye_V"].astype("f8"), *wear.eyeballs(Z), Z["eye_W"].astype("f8"), g.mat("eyes", g.tex(jpg(e[..., :3], 85)), rough=.15))
    # clothes as they hang when he stands, brought back to the rest pose
    ix = D["shorts_idx"]; j = [cloth.undo(P, D["shorts"], D["shorts_W"], T), D["shorts_W"]]; X, W = j; ks = np.unique(np.r_[np.arange(0, ix.shape[1], 5), ix.shape[1] - 1]); kc = np.arange(0, ix.shape[2], 4); F0, U0, _ = cloth.shorts_faces(ix, D["shorts_cut"]); a, b = look(D["shorts"], F0, U0, D["shorts"], P.look.canvas(), 2048); F1, U1 = [], []; m0, n0 = ix.shape[1] - 1, ix.shape[2] - 1
    for h in (0, 1):
        u = U0[h * m0 * n0:(h + 1) * m0 * n0]; u = (u if h == 0 else u[:, ::-1]).reshape(m0, n0, 4, 2); G = np.zeros((m0 + 1, n0 + 1, 2)); G[:-1, :-1], G[1:, :-1], G[1:, 1:], G[:-1, 1:] = u[:, :, 0], u[:, :, 1], u[:, :, 2], u[:, :, 3]; I, G = ix[h][ks][:, kc], G[ks][:, kc]; q = lambda A: np.stack([A[:-1, :-1], A[1:, :-1], A[1:, 1:], A[:-1, 1:]], 2).reshape((-1, 4) + A.shape[2:]); x, y = q(I), q(G); F1.append(x if h == 0 else x[:, ::-1]); U1.append(y if h == 0 else y[:, ::-1])
    F1, U1 = np.concatenate(F1), np.concatenate(U1); f = bare(D, D["shorts"][F1].mean(1)); put("shorts", X, F1[f], U1[f], W, g.mat("canvas", a, b, rough=.95, doubleSided=True))
    m2 = P.look.canvas("pocket_h.png", "pocket_c.png", (cloth.PW, cloth.PH + cloth.PF), name="canvas_light"); V, F, U = cloth.pocket(D, 0); a, b = look(V, F, U, V, m2, 1024, q=78); pm = g.mat("pocket", a, b, rough=.95, doubleSided=True)
    for h in (0, 1): V, F, U = cloth.pocket(D, h, 24, 24); f = bare(D, V[F].mean(1)); F, U = F[f], U[f]; w = cloth.near_weights(V, D["shorts"], D["shorts_W"]); put("pocket" + "LR"[h], cloth.undo(P, V, w, T), F, U, w, pm)
    W, S = below(P, D); X = cloth.undo(P, S, W, T); jm = P.look.jersey(); a, b = look(D["shirt"], D["shirt_F"], D["shirt_uv"], D["shirt"], jm, 2048, {k: D["shirt_" + k] for k in ("edge", "along", "arm", "top")}); jj = g.mat("jersey", a, b, rough=.96, doubleSided=True); put("shirt", *thin(X, D["shirt_F"], D["shirt_uv"], W, .12), jj)
    V, F, U = cloth.collar(D, wear.tree(person.skin(P.V, P.W, T), P.F)); w = cloth.near_weights(V, D["shirt"], W); put("collar", cloth.undo(P, V, w, T), F, U, w, g.mat("collar", factor=(.075, .095, .115, 1), rough=.96, doubleSided=True))
    # boot, sock, cap
    V, W, F, U = wear.boot(P); a = shrink(bake(V, F, U, V, P.look.leather(), 2048, "color"), 2); nn = picture(person.SRC + "boot_nor.jpg")[..., :3]; put("boot", *(lambda v, f, u, w: (v, f, u, w))(*thin(V, F, U, W, .22)), g.mat("boot", g.tex(jpg(a, 84)), g.tex(jpg(shrink(nn, nn.shape[0] // 1024) if nn.shape[0] > 1024 else nn, 82)), rough=.75))
    V, W, F, U = wear.sock(P, n=96, m=34); put("sock", V, F, U, W, g.mat("sock", *look(V, F, U, V, P.look.wool(), 1024, q=76), rough=1.))
    V, W, F, U, k = wear.cap(P); cl = np.isin(k, (0, 2, 5, 6)); a = shrink(bake(V, F[cl], U[cl], V, P.look.capcloth(), 1024, "color"), 1); nn = picture(person.SRC + "cap_nor.jpg")[..., :3]; r = np.unique(F[cl]); i = -np.ones(len(V), int); i[r] = np.arange(len(r)); put("cap", *thin(V[r], i[F[cl]], U[cl], W[r], .10), g.mat("cap", g.tex(jpg(a, 80)), g.tex(jpg(shrink(nn, max(1, nn.shape[0] // 512)), 78)), rough=.95, doubleSided=True))
    js = open(HERE + "/person.mjs").read(); import re
    for k, v in (("WALK", rig.WALK), ("SPREAD", rig.SPREAD), ("TOGETHER", rig.TOGETHER), ("ANGLES", rig.ANGLES)): js = re.sub(r"/\*%s\*/.*?/\*END\*/" % k, lambda m: "/*%s*/%s/*END*/" % (k, json.dumps(v, separators=(",", ":"))), js, flags=re.S)
    open(HERE + "/person.mjs", "w").write(js); f = HERE + "/person.glb"; g.save(f); print("person.glb: %.2f MB, %d triangles" % (os.path.getsize(f) / 1e6, sum(g.j["accessors"][p["primitives"][0]["indices"]]["count"] for p in g.j["meshes"]) // 3))
if __name__ == "__main__": bpy.ops.wm.read_factory_settings(use_empty=True); main()
