"""How near the sound leg comes to the machine while he moves.   python person/clear.py [grow_side_mm grow_front_mm] [left] [motion.json ...]
Needs the meshes of the leg in ~/v2/out (or $LEG_OUT). The machine's shank and foot are widened by grow_side on both sides (guards) and moved forward by grow_front at the front of the shin. Distance: from points of boot, sock and skin to points of the leg (spacing about 3 mm, so good to about 2 mm)."""
import sys, os, types, json, numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
for n in ("bpy", "mathutils", "mathutils.bvhtree"): sys.modules[n] = types.ModuleType(n)      # nothing here draws
sys.modules["mathutils"].Vector = None; sys.modules["mathutils.bvhtree"].BVHTree = None
import rig, wear, motion, person
def leg(side, front):
    G = {}; O = os.environ.get("LEG_OUT") or os.path.expanduser("~/v2/out"); r = np.random.default_rng(0)
    for mod in ("socket", "knee", "frame", "covers", "ankle", "foot"):
        Z = np.load(f"{O}/{mod}.npz"); J = json.load(open(f"{HERE}/../v2/out/{mod}.json"))
        for p in J["parts"]:
            if p["id"] + ":v" not in Z.files: continue
            v, f = Z[p["id"] + ":v"].astype(float), Z[p["id"] + ":f"]; t = v[f]; A = np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1) / 2; n = int(min(A.sum() / 12, 30000)) + 1; i = r.choice(len(f), n, p=A / A.sum()); b = r.dirichlet((1, 1, 1), n); q = np.einsum("ij,ijk->ik", b, t[i])
            for m in p["T"]: m = np.array(m).reshape(3, 4); w = (q @ m[:, :3].T + m[:, 3]) / 1000; G.setdefault("thigh" if p["group"] == "thigh" else "foot" if p["group"] == "foot" else "shank", []).append(w)
    G = {k: np.concatenate(v) for k, v in G.items()}
    for k in ("shank", "foot"): G[k][:, 1] += np.sign(G[k][:, 1]) * side * np.clip(np.abs(G[k][:, 1]) / .02, 0, 1)
    if "left" in sys.argv:                                      # the solids as they are for the left leg, seen in the mirror in which the person is worked out
        for v in G.values(): v[:, 1] *= -1
    for v in G.values(): v[:, 2] += rig.LIFT
    s = G["shank"]; s[:, 0] += front * np.clip(s[:, 0] / .02, 0, 1); return G
def main():
    a = [q for q in sys.argv[1:] if q.replace(".", "").isdigit()]; side, front = [float(q) / 1000 for q in (a + ["0", "0"])[:2]] if a else (0., 0.); Z = np.load(HERE + "/src/body.npz"); J = {str(k): v for k, v in zip(Z["jn"], Z["jp"])}; H, C = rig.constants(J); P = types.SimpleNamespace(H=H, C=C, V=Z["V"].astype(float), W=Z["W"].astype(float), names=[str(n) for n in Z["names"]]); bv, bw = wear.boot(P)[:2]; rig.SOLES["L"] = wear.sole(bv, H)
    calf = (P.W[:, [P.names.index(b) for b in ("shin.L", "thigh.L")]].sum(1) > .5) & (P.V[:, 2] < .72) & (P.V[:, 2] > .16); bv, bw = bv[::4], bw[::4]; V = np.r_[bv, P.V[calf]]; W = np.r_[bw, P.W[calf]]; nb = len(bv); G = leg(side, front); w = {k: (v[:, 1].max() - v[:, 1].min()) * 1000 for k, v in G.items()}; print("machine: shank %.0f mm wide, foot %.0f mm wide" % (w["shank"], w["foot"])); T = {k: cKDTree(v) for k, v in G.items()}
    for name in ["walk", "stumble"] + [q for q in sys.argv[1:] if q.endswith(".json")]:
        poses, fps, _ = motion.named(P, name); best = {}
        for i, q in list(enumerate(poses))[::2]:
            M = rig.world(rig.local(q, C), H, q["root"]); X = person.skin(V, W, np.stack([M[b] for b in P.names]))
            for k, b in (("thigh", "thigh.R"), ("shank", "shin.R"), ("foot", "foot.R")):
                R = np.linalg.inv(M[b]); d, j = T[k].query(X @ R[:3, :3].T + R[:3, 3], distance_upper_bound=.25, workers=-1); c = d - (V[:, 1] * 0)
                for part, s in (("boot", slice(0, nb)), ("calf and thigh", slice(nb, None))):
                    e = int(np.argmin(d[s])) + (s.start or 0); best.setdefault((part, k), (9., 0, 0)); best[part, k] = min(best[part, k], (float(d[e]), i / fps, float(X[e, 2])))
        for (part, k), (d, t, z) in sorted(best.items(), key=lambda q: q[1][0])[:4]: print("  %s: %s to machine %s: %.0f mm at %.2f s, %.0f mm over the floor" % (name, part, k, d * 1000, t, z * 1000))
if __name__ == "__main__": main()
