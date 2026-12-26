"""THE SKELETON, and what a joint angle means. Used by Blender (person.py), by the light model (light.py) and, line for line, by person.mjs.
Every bone rests with its axes along x forward, y left, z up. A pose is one small rotation for each bone, in those axes, and one move of the pelvis.
All angles are degrees; zero is a man standing straight with hanging arms."""
import os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
def floor():
    """how far the floor lies under z=0 of the leg's own coordinates, metres (FLOOR_Z in v2/layout.py). Here the floor is always z=0, so the machine stands that much higher than in its own coordinates"""
    import re; m = re.search(r"^FLOOR_Z\s*=\s*(-?[\d.]+)", open(HERE + "/../v2/layout.py").read(), re.M); return -float(m.group(1)) / 1000
LIFT = floor()
FING = ("thumb", "index", "middle", "ring", "little")
PARENT = {"pelvis": None, "spine": "pelvis", "chest": "spine", "neck": "chest", "head": "neck"}
AT = {"pelvis": "pelvis", "spine": "spine-4", "chest": "spine-2", "neck": "neck", "head": "head"}      # the MakeHuman joint each bone turns about
for s, m in ((".L", "l-"), (".R", "r-")):
    for b, p, j in (("clavicle", "chest", "clavicle"), ("upperarm", "clavicle", "shoulder"), ("forearm", "upperarm", "elbow"), ("forearm_twist", "forearm", None), ("hand", "forearm_twist", "hand"), ("thigh", "pelvis", "upper-leg"), ("shin", "thigh", "knee"), ("foot", "shin", "ankle"), ("toes", "foot", "foot-1")):
        PARENT[b + s] = p + s if p not in PARENT else p; AT[b + s] = j and m + j
    for i, f in enumerate(FING):
        for k in 1, 2, 3: PARENT[f"{f}{k}{s}"] = f"{f}{k-1}{s}" if k > 1 else "hand" + s; AT[f"{f}{k}{s}"] = f"{m}finger-{i+1}-{k+0 if i==0 else k}"
BONES = list(PARENT); DROP = 3.                                 # the shoulders hang: MakeHuman holds them up
def rot(ax, deg):
    x, y, z = np.asarray(ax, float) / np.linalg.norm(ax); a = np.radians(deg); c, s = np.cos(a), np.sin(a); return np.array([[c+x*x*(1-c), x*y*(1-c)-z*s, x*z*(1-c)+y*s], [y*x*(1-c)+z*s, c+y*y*(1-c), y*z*(1-c)-x*s], [z*x*(1-c)-y*s, z*y*(1-c)+x*s, c+z*z*(1-c)]])
X, Y, Z = np.eye(3)
def unit(v): return v / np.linalg.norm(v)
def constants(J):
    """J: joint name -> place. Gives the place of every bone and the fixed axes of arms and fingers."""
    H = {b: J[AT[b]] if AT[b] else None for b in BONES}
    for s, sg in ((".L", 1), (".R", -1)): H["forearm_twist" + s] = (H["forearm" + s] + H["hand" + s]) / 2
    H["thigh.R"] = np.array([0., -.004, H["thigh.R"][2]]); H["shin.R"] = np.array([0., 0., .500 + LIFT]); H["foot.R"] = np.array([0., 0., .092 + LIFT]); H["toes.R"] = np.array([.12, 0., .02 + LIFT])      # the right leg is the machine's
    C = {}
    for s, sg in ((".L", 1), (".R", -1)):
        up, fo = unit(H["forearm" + s] - H["upperarm" + s]), unit(H["hand" + s] - H["forearm" + s]); d = unit(np.array([.02, sg * .035, -1.])); ax = np.cross(up, d); C["hang" + s] = rot(ax, np.degrees(np.arcsin(np.linalg.norm(ax))) if up @ d > 0 else 90)      # from the arm of the mesh to a hanging arm
        fwd = C["hang" + s] @ fo; C["hinge" + s] = unit(np.cross(up, fo)); C["bent" + s] = float(np.degrees(np.arccos(up @ fo)))                                       # the elbow's own axis; the mesh is a little bent already
        k = {f: H[f"{f}1{s}"] for f in FING}; across = unit(k["index"] - k["little"]); C["fist" + s] = across; C["flat" + s] = unit(np.cross(across, fo)); C["fore" + s] = fo
    return H, C
ANGLES = "hip_R hip_L hip_out_R hip_out_L hip_turn_L knee_R knee_L ankle_R ankle_L toes_L trunk trunk_side trunk_turn pelvis_turn pelvis_side pelvis_tilt head head_turn head_side shoulder_R shoulder_L shoulder_out_R shoulder_out_L shoulder_turn_R shoulder_turn_L elbow_R elbow_L palm_R palm_L wrist_R wrist_L grip_R grip_L".split()
SPREAD = dict(thumb=24., index=8., middle=2., ring=-5., little=-12.); TOGETHER = dict(thumb=46., index=36., middle=14., ring=-4., little=-30.); THUMB = 19.      # the mesh holds its fingers apart: how far each turns sideways in an open hand, and in one that hangs half closed (chosen so that the finger tips lie about 22 mm apart and the thumb beside the index)
def local(a, C):
    """the rotation of each bone inside its parent"""
    g = lambda k, d=0.: float(a.get(k, d)); R = {b: np.eye(3) for b in BONES}
    bad = [k for k in a if k not in ANGLES and k not in ("root", "stand", "travel", "sole")]
    if bad: raise KeyError("no such joint angle: %s; there are: %s" % (bad, " ".join(ANGLES)))
    R["pelvis"] = rot(Z, g("pelvis_turn")) @ rot(X, g("pelvis_side")) @ rot(Y, g("pelvis_tilt"))
    for b, f in (("spine", .5), ("chest", .5)): R[b] = rot(Z, f * g("trunk_turn")) @ rot(X, -f * g("trunk_side")) @ rot(Y, f * g("trunk"))
    for b, f, h in (("neck", .4, 12), ("head", .6, -8)): R[b] = rot(Z, f * g("head_turn")) @ rot(X, -f * g("head_side")) @ rot(Y, f * g("head") + h)       # nobody carries his head like a post
    for s, q, sg in ((".L", "_L", 1), (".R", "_R", -1)):
        R["thigh" + s] = rot(X, sg * g("hip_out" + q)) @ rot(Y, -g("hip" + q)) @ rot(Z, sg * (g("hip_turn_L") if sg > 0 else 0)); R["shin" + s] = rot(Y, g("knee" + q)); R["foot" + s] = rot(Y, -g("ankle" + q))
        so, sf = g("shoulder_out" + q), g("shoulder" + q); lift = max(0., so - 30) * .3 - DROP
        R["clavicle" + s] = rot(X, sg * lift) @ rot(Z, -sg * .08 * sf); H = C["hang" + s]
        R["upperarm" + s] = rot(X, sg * (so - lift)) @ rot(Y, -sf) @ rot(Z, sg * g("shoulder_turn" + q)) @ H
        R["forearm" + s] = rot(C["hinge" + s], g("elbow" + q, 12) - C["bent" + s]); p = sg * g("palm" + q, 22.); R["forearm_twist" + s] = rot(C["fore" + s], p * .5); R["hand" + s] = rot(C["fore" + s], p * .5) @ rot(C["fist" + s], -sg * g("wrist" + q, 7.))
        k = g("grip" + q, .42)
        t = min(1., max(0., k / .28))
        for f, w in zip(FING, (.40, .62, .88, 1.04, 1.18)):
            for i, m in ((1, 62), (2, 88), (3, 55)): R[f"{f}{i}{s}"] = rot(C["fist" + s], -sg * k * w * m) @ (rot(C["flat" + s], SPREAD[f] + t * (TOGETHER[f] - SPREAD[f])) if i == 1 else np.eye(3))
        R["thumb1" + s] = rot(C["fist" + s], sg * THUMB * t) @ R["thumb1" + s]
    R["toes.L"] = rot(Y, -g("toes_L")); return R
def world(R, H, move=(0, 0, 0)):
    """4x4 of every bone: where a point that was at p in the rest pose goes"""
    M = {}
    for b in BONES:
        T = np.eye(4); T[:3, :3] = R[b]; T[:3, 3] = H[b] - R[b] @ H[b]; M[b] = T if PARENT[b] is None else M[PARENT[b]] @ T
    S = np.eye(4); S[:3, 3] = move; return {b: S @ m for b, m in M.items()}
# points that can touch the ground, in the rest pose: his boot (as places from the ankle; wear.sole puts the real ones here) and the artificial sole, taken from its mesh by feet.py
SOLES = {"L": [("foot.L", (-.075, 0, 0)), ("toes.L", (.13, 0, 0)), ("toes.L", (.195, 0, .012))], "R": [("foot.R", tuple(p)) for p in json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "src/sole_machine.json")))]}
def touching(V):
    """the few points of a sole that can be the lowest when it rolls and tips"""
    out = {int((V[:, 2] + V[:, 0] * np.tan(q) + V[:, 1] * np.tan(r)).argmin()) for q in np.radians([-45, -35, -25, -20, -15, -11, -8, -5, -3, -1, 0, 1, 3, 5, 8, 11, 15, 20, 30, 45]) for r in np.radians([-7, -4, -2, 0, 2, 4, 7])}; return V[sorted(out)]
def low(M, H, k):
    """height of the lowest point of a sole; k: L or R"""
    f = H["foot.L"] if k == "L" else np.zeros(3); return min((M[b] @ np.array([p[0] + f[0], p[1] + f[1], p[2], 1]))[2] for b, p in SOLES[k])
def solve(a, H, C):
    """pose -> world matrix of every bone. With stand="both" the artificial foot is put on the ground first; then the sound knee (and, if it cannot reach, the pelvis) gives way until the boot stands too. What had to change is in ["changed"]"""
    M = world(local(a, C), H)
    if "root" in a: return world(local(a, C), H, a["root"])
    st = a.get("stand"); changed = {}
    if not st: return M
    if st == "both":
        gap = lambda q: (lambda m: low(m, H, "L") - low(m, H, "R"))(world(local(q, C), H)); q = dict(a)
        for key, r, n in (("knee_L", 25, 26), ("pelvis_side", 7, 15)):      # the nearest angle that closes the gap
            c = float(q.get(key, 0)); t = np.linspace(max(0., c - r) if key == "knee_L" else c - r, c + r, n); g = np.array([gap(q | {key: v}) for v in t]); z = np.where(g[:-1] * g[1:] <= 0)[0]
            if len(z): v = [t[i] - g[i] * (t[i + 1] - t[i]) / (g[i + 1] - g[i] + 1e-15) for i in z]; q[key] = min(v, key=lambda x: abs(x - c)); changed[key] = float(q[key]); break
            if np.abs(g).min() < .004: q[key] = t[np.abs(g).argmin()]; changed[key] = float(q[key]); break
            q[key] = t[np.abs(g).argmin()]; changed[key] = float(q[key])
        a = q; M = world(local(a, C), H); st = "R"
    M = world(local(a, C), H, (0, 0, -low(M, H, st))); M["changed"] = changed; return M
# ------------------------------------------------ poses with names. Angles of level walking, rounded from common gait charts (assumed), the artificial knee nearly straight in stance as such knees are
WALK = {
    "stand": dict(stand="both", shoulder_out_L=8, shoulder_out_R=8, elbow_L=14, elbow_R=14, ankle_L=0),
    "mid_stance": dict(stand="R", shoulder_out_L=8, shoulder_out_R=8, hip_R=3, knee_R=3, ankle_R=4, hip_L=8, knee_L=58, ankle_L=-6, toes_L=4, pelvis_side=2, trunk=2, shoulder_R=-2, shoulder_L=2, elbow_R=16, elbow_L=20),
    "heel_strike": dict(stand="both", shoulder_out_L=8, shoulder_out_R=8, hip_R=24, knee_R=3, ankle_R=0, hip_L=-16, knee_L=22, ankle_L=10, toes_L=24, pelvis_turn=5, trunk_turn=-9, trunk=3, shoulder_R=-20, shoulder_L=18, elbow_R=14, elbow_L=30),
    "push_off": dict(stand="both", shoulder_out_L=8, shoulder_out_R=8, hip_R=-18, knee_R=28, ankle_R=-6, hip_L=24, knee_L=8, ankle_L=2, toes_L=8, pelvis_turn=-5, trunk_turn=9, trunk=3, shoulder_R=22, shoulder_L=-18, elbow_R=30, elbow_L=14),
    "swing": dict(stand="L", shoulder_out_L=8, shoulder_out_R=8, hip_R=20, knee_R=60, ankle_R=2, hip_L=2, knee_L=6, ankle_L=5, pelvis_side=-2, trunk=3, shoulder_R=3, shoulder_L=-2, elbow_R=22, elbow_L=16),
}
