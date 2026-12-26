"""Do his feet stand on the floor? Measured on what is drawn, not on the few points the pose is fitted with: the lowest point of the boot's mesh and of the machine's foot (v2/out/foot.npz, or $LEG_OUT) over FLOOR_Z, for every picture.
  blender -b -P person/feet.py -- walk stumble still@0.02 [some/motion.json]     prints millimetres, picture by picture; ends with an error if the lower foot is more than 1 mm over or in the floor
  python person/feet.py sole                                                     takes the points of the machine's sole from its mesh -> src/sole_machine.json: again after every change of that sole"""
import sys, os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import rig
def machine():
    """what is low in the machine's foot, as the sums of this folder see it: turned over, metres, floor at 0"""
    Z = np.load((os.environ.get("LEG_OUT") or os.path.expanduser("~/v2/out")) + "/foot.npz"); S = []
    for p in json.load(open(HERE + "/../v2/out/foot.json"))["parts"]:
        for t in p["T"]: m = np.array(t).reshape(3, 4); S.append(Z[p["id"] + ":v"] @ m[:, :3].T + m[:, 3])
    S = np.concatenate(S) / 1000 * [1, -1, 1] + [0, 0, rig.LIFT]; return S[S[:, 2] < .06]
def main(names):
    import bpy; bpy.ops.wm.read_factory_settings(use_empty=True); import person, motion, wear
    P = person.add(); S = machine(); V, W = wear.boot(P)[:2]; k = V[:, 2] < .06; V, W = V[k], W[k]; bad = 0
    def low(a): M = rig.solve({k: v for k, v in a.items() if k not in ("travel", "sole")}, P.H, P.C); f = M["foot.R"]; return 1000 * (S @ f[2, :3] + f[2, 3]).min(), 1000 * person.skin(V, W, np.stack([M[n] for n in P.names]))[:, 2].min()
    for n in names:
        if n.startswith("still@"): w = motion.walk(P, strides=2.); w = [w[int(round((1 + float(n[6:])) / 2 * (len(w) - 1)))]]
        else: w = motion.named(P, n)[0]
        h = np.array([low(a) for a in w]); print("%s, floor at z %.0f mm. picture: machine's sole / boot over the floor, mm" % (n, -1000 * rig.LIFT))
        for i in range(0, len(h), 8): print("  " + "  ".join("%3d: %5.1f /%5.1f" % (i + j, *q) for j, q in enumerate(h[i:i + 8])))
        l = h.min(1); no = np.where(np.abs(l) > 1)[0]; bad += len(no); print("%s: the lower foot is between %.1f and %.1f mm over the floor; outside 1 mm in %d of %d pictures %s" % (n, l.min(), l.max(), len(no), len(h), no[:20].tolist()))
    sys.exit(1 if bad else 0)
if __name__ == "__main__":
    if sys.argv[1:] == ["sole"]: q = rig.touching(machine()); json.dump(np.round(q, 5).tolist(), open(HERE + "/src/sole_machine.json", "w")); print(len(q), "points, lowest %.2f mm over the floor" % (1000 * q[:, 2].min()))
    else: main(sys.argv[sys.argv.index("--") + 1:])
