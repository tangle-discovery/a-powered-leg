"""Brings the scanned boot and the cap (Objaverse copies of two CC-BY models, see LICENCES.md) into his coordinates and keeps only what is needed.
  python person/assets.py      reads $PERSON_SRC/obja/*.glb (see fetch.sh), writes person/src/boot.npz cap.npz and their pictures"""
import os, numpy as np, trimesh
from PIL import Image
HERE = os.path.dirname(os.path.abspath(__file__)); SRC = os.environ.get("PERSON_SRC") or os.path.expanduser("~/person_work/src"); O = HERE + "/src/"
def read(uid):
    s = trimesh.load(f"{SRC}/obja/{uid}.glb"); out = []
    for n in s.graph.nodes_geometry:
        T, g = s.graph[n]; m = s.geometry[g].copy(); m.apply_transform(T); out.append((g, m))
    return out
def pics(m, name, q=90, size=1024):
    t = m.visual.material; d = {}
    for k, s in (("baseColorTexture", "col"), ("metallicRoughnessTexture", "orm"), ("normalTexture", "nor")):
        im = getattr(t, k, None)
        if im is not None: im.convert("RGB").resize((size, size)).save(f"{O}{name}_{s}.jpg", quality=q); d[s] = im.size
    print(name, d, "factors", t.baseColorFactor, t.metallicFactor, t.roughnessFactor)
PLAIN = [((146, 426, 260, 484), (0, 52)), ((334, 440, 366, 532), (-9, -96)), ((842, 224, 942, 268), (-142, 130)), ((866, 268, 922, 316), (-140, 130)), ((908, 570, 968, 634), (-170, -200)), ((464, 706, 562, 766), (240, -330)), ((160, 526, 256, 572), (0, -44)), ((862, 884, 950, 974), (0, 90))]
def unmark():
    """the maker's names and signs on the scan are painted over with leather from beside them: this man advertises nobody"""
    for s in ("col", "nor", "orm"):
        a = np.asarray(Image.open(f"{O}boot_{s}.jpg")).astype("f4")
        for (x0, y0, x1, y1), (dx, dy) in PLAIN:
            h, w = y1 - y0, x1 - x0; d = a[y0:y1, x0:x1]
            if y0 > 880: b = d * 0 + np.median(np.r_[d[:4].reshape(-1, 3), d[-4:].reshape(-1, 3)], 0)
            else: b = a[y0 + dy:y1 + dy, x0 + dx:x1 + dx].copy()
            ring = np.ones((h, w), bool); ring[5:-5, 5:-5] = False; b = b * (np.median(d[ring], 0) + 1) / (np.median(b[ring], 0) + 1) if s == "col" else b - np.median(b, 0) + np.median(d[ring], 0)
            yy, xx = np.mgrid[:h, :w]; f = np.clip(np.minimum(np.minimum(yy, h - 1 - yy), np.minimum(xx, w - 1 - xx)) / 6., 0, 1)[..., None]; a[y0:y1, x0:x1] = d * (1 - f) + b * f
        Image.fromarray(a.clip(0, 255).astype("u1")).save(f"{O}boot_{s}.jpg", quality=92)
def boot():
    m = read("d9506d9a318e4c56ac3d8ab273bd2540")[0][1]; v = np.asarray(m.vertices); low = v[v[:, 1] < .02][:, [0, 2]]; c = low.mean(0); ax = np.linalg.svd(low - c, full_matrices=False)[2][0]; h = (v[:, [0, 2]] - c) @ ax
    if v[h > 0, 1].mean() > v[h < 0, 1].mean(): ax = -ax                                                             # the toe is the low end
    x = np.array([ax[0], 0, ax[1]]); y = np.cross([0, 1, 0], x); p = v - np.array([c[0], 0, c[1]]); p = np.c_[p @ x, -(p @ y), p[:, 1]]           # -y: the scan is a right boot, he needs a left one
    p[:, 0] -= p[:, 0].min(); s = .305 / p[:, 0].max(); p *= s; f = np.asarray(m.faces)[:, ::-1]; print("boot scaled by %.3f to %.3f long, %.3f high; %d faces" % (s, p[:, 0].max(), p[:, 2].max(), len(f)))
    np.savez_compressed(O + "boot.npz", V=p.astype("f4"), F=f.astype("i4"), T=np.asarray(m.visual.uv, "f4")); pics(m, "boot", 96); unmark()
def cap():
    M = read("1c1d34d73fd94e6b9e8f82b1eb7194a0"); vs, fs, us, mi, n = [], [], [], [], 0
    for k, (g, m) in enumerate(M): print(k, g, len(m.faces), m.bounds.round(1).tolist()); v = np.asarray(m.vertices); vs.append(np.c_[v[:, 2], v[:, 0], v[:, 1]] * .001); fs.append(np.asarray(m.faces) + n); us.append(np.asarray(m.visual.uv)); mi.append(np.full(len(m.faces), k)); n += len(v); k == 0 and pics(m, "cap")
    np.savez_compressed(O + "cap.npz", V=np.concatenate(vs).astype("f4"), F=np.concatenate(fs).astype("i4"), T=np.concatenate(us).astype("f4"), M=np.concatenate(mi).astype("i4"))
def pits():
    """where dust stays on the boot: the hollows of its relief (seams, creases, eyelets), found from the direction map"""
    from PIL import Image; from scipy.ndimage import gaussian_filter as g
    A = np.asarray(Image.open(O + "boot_nor.jpg").convert("RGB")).astype("f4") / 127.5 - 1; best = None
    for s in (1, -1):                                          # does green point up or down in the picture: the right one makes a surface that closes
        x, y = g(A[..., 0], 2), s * g(A[..., 1], 2); curl = float((np.gradient(x, axis=0) - np.gradient(y, axis=1)).std()); best = min(best or (9., 0), (curl, s))
    q = -sum(np.maximum(-3., np.gradient(g(A[..., 0], w), axis=1) + best[1] * np.gradient(g(A[..., 1], w), axis=0)) * w for w in (1.2, 2.5, 5.)); q = np.clip((q - .10) / .45, 0, 1); q = np.maximum(q, .8 * g(q, 1.5)); Image.fromarray((q * 255).astype("u1")).save(O + "boot_pit.jpg", quality=88); print("hollows: %.0f %% of the boot" % (100 * q.mean()), best)
if __name__ == "__main__": boot(); cap(); pits()
