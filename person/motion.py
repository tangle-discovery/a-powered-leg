"""HOW HE MOVES: joint angles over time for the rig, from the motion the leg was designed with.
Hip, knee and ankle: analysis/gait/gait.json (mean of published walks at that speed; the sound leg is given the same curve half a stride later: assumed). The way the pelvis travels is computed: a sole that carries does not slide and does not sink.
Pelvis turn and list, trunk, arms and fingers: small smooth swings of the usual size (assumed)."""
import os, json, numpy as np
import rig
HERE = os.path.dirname(os.path.abspath(__file__))
NARROW = dict(L=-2.2, R=-1.)                                    # thighs lean inwards, so the feet pass about 130 mm apart instead of 180 (assumed)
STOP = 20.                                                     # the machine's ankle turns 20 degrees each way (v2/shoot.py pose)
def table(case): return json.load(open(HERE + "/../analysis/gait/gait.json"))["cases"][case]
def bend(r): f = lambda a, b: (lambda t: t * t * (3 - 2 * t))(np.clip((r - a) / (b - a), 0, 1)); return f(.30, .36) * (1 - f(.62, .80))      # when the sole bends at the ball: it straightens during the swing, not in one picture
def share(r): return float(np.clip(r / .10, 0, 1) * np.clip((.61 - r) / .11, 0, 1)) if r < .61 else 0.                       # how much of him a leg carries at its own phase
TOUCH = .615                                                    # a foot is on the ground for this share of its own stride: walking has no flight, one foot always carries and both do while the weight goes over
def soles(P, poses, sd, hip, knee, ankle, z, every=False):
    """height of the lowest point of one sole in every picture at once (the same sums as rig.local, rig.world and rig.low, for one leg)"""
    ax = lambda k, d: np.moveaxis(np.array({0: [[1 + 0 * d, 0 * d, 0 * d], [0 * d, np.cos(d), -np.sin(d)], [0 * d, np.sin(d), np.cos(d)]], 1: [[np.cos(d), 0 * d, np.sin(d)], [0 * d, 1 + 0 * d, 0 * d], [-np.sin(d), 0 * d, np.cos(d)]], 2: [[np.cos(d), -np.sin(d), 0 * d], [np.sin(d), np.cos(d), 0 * d], [0 * d, 0 * d, 1 + 0 * d]]}[k]), 2, 0); g = lambda k: np.radians([float(a.get(k, 0)) for a in poses]); d = np.radians; H = P.H; q = "." + sd; sg = 1 if sd == "L" else -1
    pel = ax(2, g("pelvis_turn")) @ ax(0, g("pelvis_side")) @ ax(1, g("pelvis_tilt")); chain = [("thigh" + q, "pelvis", ax(0, sg * g("hip_out_" + sd)) @ ax(1, -d(hip)) @ ax(2, g("hip_turn_L") if sd == "L" else 0 * z)), ("shin" + q, "thigh" + q, ax(1, d(knee))), ("foot" + q, "shin" + q, ax(1, -d(ankle))), ("toes" + q, "foot" + q, ax(1, -g("toes_L") if sd == "L" else 0 * z))]; R = pel; at = np.tile(H["pelvis"], (len(z), 1)); M = {}
    for b, p, L in chain: at = at + R @ (H[b] - H[p]); R = R @ L; M[b] = (R, at)
    f = H["foot.L"] if sd == "L" else np.zeros(3); q = np.array([(M[b][1] + M[b][0] @ (np.array([v[0] + f[0], v[1] + f[1], v[2]]) - H[b]))[:, 2] for b, v in rig.SOLES[sd]]) + z; return q if every else q.min(0)
def plant(P, poses, phases, ring):
    """sets the feet on the ground for this body: the table belongs to a mean of other bodies, and its sound leg is the other leg half a stride later. The machine's knee and ankle stay as published; the pelvis takes the height at which its foot stands. The sound hip, knee and ankle, and by a trace the hip of the machine's side, change as little as they can until each foot that carries touches. -> height of the pelvis"""
    n = len(poses); m = n - 1 if ring else n; sole = lambda a, sd, z: rig.low(rig.world(rig.local(a, P.C), P.H, (0, 0, z)), P.H, sd); on = {sd: np.array([(p[sd == "L"] % 1) < TOUCH for p in phases]) for sd in "RL"}
    names = ("hip_R", "hip_L", "knee_L", "ankle_L"); give = np.array([1.5, 5., 6., 7., 20.]); jerk = np.array([.3, .5, .8, .8, 1.])      # how readily each changes and bends its course: degrees, the last one the pelvis in mm
    base = np.array([[a[k] for k in names] for a in poses]); z0 = np.array([-min(sole(a, sd, 0.) for sd in "RL" if on[sd][i] or not on["L" if sd == "R" else "R"][i]) for i, a in enumerate(poses)]); X = np.zeros((n, 5)); K = 5 * m
    def at(X, sd, d=np.zeros(5), every=False): Y = X + d; q = dict(zip(names, (base + Y[:, :4]).T)); return 1000 * soles(P, poses, sd, q["hip_" + sd], q["knee_L"] if sd == "L" else kR, q["ankle_L"] if sd == "L" else aR, z0 + Y[:, 4] / 1000, every)
    kR, aR = [np.array([a[k] for a in poses]) for k in ("knee_R", "ankle_R")]
    before = {sd: at(X, sd) for sd in "RL"}; assert max(abs(before[sd][i] - 1000 * sole(poses[i], sd, z0[i])) for sd in "RL" for i in range(0, n, 17)) < 1e-3; I = np.eye(m); S = np.roll(I, 1, 0) + np.roll(I, -1, 0) - 2 * I
    if not ring: S[0] = S[-1] = 0
    bend0 = S @ (z0[:m] * 1000); A0 = np.zeros((K, K))
    for k in range(5): A0[k::5, k::5] += I / give[k] ** 2 + S.T @ S / jerk[k] ** 2
    for turn in range(24):                                      # all pictures at once: touch where a foot carries, change little, move smoothly
        A = A0.copy(); r = np.zeros(K); x = X[:m]
        for k in range(5): r[k::5] = x[:, k] / give[k] ** 2 + S.T @ (S @ x[:, k] + (bend0 if k == 4 else 0.)) / jerk[k] ** 2
        for sd in "RL":
            Q = at(X, sd, every=True)[:, :m]; D = [None if (k < 4 and names[k][-1] != sd) else (at(X, sd, .3 * np.eye(5)[k], True)[:, :m] - Q) / .3 for k in range(5)]; along = np.array([v[0] for b, v in rig.SOLES[sd]])
            for i in range(m):
                go = on[sd][i]; c = int(Q[:, i].argmin()); far = np.where(np.abs(along - along[c]) > .06)[0]; rows = [c, int(far[Q[far, i].argmin()])]      # a flat foot stands on both its ends: the lowest point, and the lowest far from it
                for u, p in enumerate(rows):
                    h = Q[p, i]; goal = 0. if go else 4.
                    if (u or not go) and h >= goal: continue
                    J = np.array([0. if d is None else d[p, i] for d in D]); w = 1 / .05 ** 2 if go else 1.; q = slice(5 * i, 5 * i + 5); A[q, q] += w * np.outer(J, J); r[q] += w * J * (h - goal)
        step = np.linalg.solve(A, -r).reshape(m, 5); X[:m] += np.clip(step, -6, 6) * (.7 if turn < 2 else 1. if turn < 6 else .5); X[:m, 2] = np.maximum(X[:m, 2], -base[:m, 2])
        if ring: X[-1] = X[0]
        off = max(max(np.abs(at(X, sd)[on[sd]]).max() for sd in "RL"), -min(at(X, sd).min() for sd in "RL"))      # heel and toe take turns at being lowest, so the solution flickers: the best one is kept
        if turn == 0 or off < best[0]: best = (off, X.copy())
    X = best[1]
    z = z0 + X[:, 4] / 1000
    if ring: z[-1] = z[0]
    for i, a in enumerate(poses): a.update({k: float(v) for k, v in zip(names, base[i] + X[i, :4])})
    before = {k: v / 1000 for k, v in before.items()}
    after = {sd: np.array([sole(a, sd, q) for a, q in zip(poses, z)]) for sd in "RL"}; f = lambda v: "%.1f" % (1000 * v); both = on["R"] & on["L"]
    print("  feet on the ground: before, the sound sole was up to %s mm off while it carries; now machine %s, sound foot %s mm at most, both while both carry %s mm, lowest point of either foot never higher than %s mm nor deeper than %s mm; changed at most: %s degrees" % (f(np.abs(before["L"][on["L"]]).max()), f(np.abs(after["R"][on["R"]]).max()), f(np.abs(after["L"][on["L"]]).max()), f(max(np.abs(after[k][both]).max() for k in "RL")), f(np.minimum(after["R"], after["L"]).max()), f(-min(after["R"].min(), after["L"].min())), ", ".join("%s %.1f" % (k, np.abs(X[:, j]).max()) for j, k in enumerate(names))))
    return z, after
def carry(P, poses, phases, n, fps, k, T, case, speed, ring):
    """puts the pelvis where the carrying feet demand it"""
    # the pelvis: height from the lower sole, forward travel from the point that touches
    def low(M, k): f = P.H["foot.L"] if k == "L" else np.zeros(3); q = [(M[b], np.array([p[0] + f[0], p[1] + f[1], p[2], 1.])) for b, p in rig.SOLES[k]]; z = [(m @ v)[2] for m, v in q]; i = int(np.argmin(z)); return z[i], q[i][1], rig.SOLES[k][i][0]
    over = max(max(0., abs(a["ankle_R"]) - STOP) for a in poses)
    for a in poses: a["ankle_R"] = float(np.clip(a["ankle_R"], -STOP, STOP))
    if over: print("%s: the published ankle goes %.0f degrees past the machine's stop at %.0f; it is held there" % (case, over, STOP))
    zs, sole = plant(P, poses, phases, ring)
    for i, a in enumerate(poses): a["sole"] = [round(1000 * float(sole[sd][i]), 2) for sd in "RL"]
    Ms = [rig.world(rig.local(a, P.C), P.H) for a in poses]; dx, clear = [0.], []
    for i, M in enumerate(Ms):
        w = dict(R=share(phases[i][0] % 1), L=share(phases[i][1] % 1)); t = sum(w.values()) + 1e-9; f = {sd: low(M, sd) for sd in "LR"}; on = [sd for sd in "LR" if w[sd] > 0]; z = -zs[i]; clear += [(f[sd][0] - z, sd, round(phases[i][sd == "L"] % 1, 2)) for sd in "LR" if .68 < phases[i][sd == "L"] % 1 < .92]
        if i: dx.append(sum(w[sd] / t * -((M[f[sd][2]] @ f[sd][1])[0] - (Ms[i - 1][f[sd][2]] @ f[sd][1])[0]) for sd in on))
    h = np.exp(-(k / 2.2) ** 2); x = np.cumsum(dx); v = x[-1] / (n / fps) if n else 0.; h2 = np.array([1.]) if n < 13 else h / h.sum(); xs = np.convolve(np.r_[x[0] - np.arange(6, 0, -1) * v / fps, x, x[-1] + np.arange(1, 7) * v / fps], h / h.sum(), "valid")
    for i, a in enumerate(poses): a["root"] = (float(xs[i] - v * i / fps), 0., float(zs[i])); a["travel"] = float(v * i / fps)
    print("walk %s: %d pictures of a stride of %.3f s; the feet carry him at %.2f m/s (published %.2f); the swinging foot clears the ground by %.0f mm in mid swing (%s, %.2f of its stride)" % (case, n, T, v, speed, 1000 * min(clear)[0], *min(clear)[1:])); return poses
def walk(P, case="level_1.25", fps=60, strides=1., phase=0., lift=4.):
    """-> list of poses (angles with "root"), one for each picture; phase 0 is the artificial heel meeting the ground. Forward travel is left out of root (the camera walks along); it is in pose["travel"]"""
    c = table(case); T = c["stride_s"]; n = int(round(T * strides * fps)); s = (phase + np.arange(n + 1) / (T * fps)); g = np.linspace(0, 1, 101); k = np.arange(-6, 7)
    def ring(y): y = np.array(y, float); y = y - (y[-1] - y[0]) * (g - .5) * (np.abs(g - .5) * 2) ** 6; f = np.fft.rfft(y[:-1]); f[14:] = 0; z = np.fft.irfft(f, 100); return lambda q: np.interp(q % 1, g, np.r_[z, z[0]])          # closed and smooth
    knee, lean, foot = (ring(c[q]) for q in ("knee_deg", "shank_lean_deg", "foot_pitch_deg")); flat = np.median([foot(q) for q in np.linspace(.15, .28, 14)]); poses = []
    for q in s:
        w = 2 * np.pi * q; a = dict(trunk=3.5 + .8 * np.cos(2 * w), pelvis_turn=4. * np.cos(w), trunk_turn=-9. * np.cos(w - .15), pelvis_side=2.2 * np.sin(w), trunk_side=1.6 * np.sin(w), head_turn=3. * np.cos(w), head=-14 + 1.5 * np.cos(2 * w + .5))
        for sd, f in (("R", 0.), ("L", .5)):
            r = q + f; kn = float(knee(r)); th = kn - float(lean(r)); pi = float(foot(r)) - flat; sw = np.sin(np.pi * np.clip(((r % 1) - .60) / .40, 0, 1)) ** 1.0 * lift; kn += 1.6 * sw; th += .8 * sw; pi += .8 * sw * 0 + sw * .6; a |= {"knee_" + sd: max(0., kn), "hip_" + sd: th, "ankle_" + sd: pi + float(lean(r))}; u = np.cos(2 * np.pi * r)
            a |= {"shoulder_" + sd: -3 - 11 * np.cos(2 * np.pi * (r - .03)), "elbow_" + sd: 17 - 6 * np.cos(2 * np.pi * (r - .10)), "shoulder_out_" + sd: ARM, "hip_out_" + sd: NARROW[sd], "grip_" + sd: dict(R=.38, L=.29)[sd] + .05 * np.sin(2 * np.pi * r)}
        rs = (q + .5) % 1; a["toes_L"] = float(np.clip(-(float(foot(q + .5)) - flat) - 4, 0, 32) * bend(rs)); a["ankle_L"] += 0.; poses.append(a)
    return carry(P, poses, [(q, q + .5) for q in s], n, fps, k, T, case, c["speed_mps"], strides >= 1)
ARM = 7.5        # degrees the upper arm stands out from the trunk: the least at which the forearm clears the hip by 2 cm over the whole stride
def clean(a): return {k: v for k, v in a.items() if k != "travel"}
def stumble(P, fps=60):
    """two strides with a trip: the swinging artificial leg is stopped at 74 in 100 of the first stride and lands late. Its angles are the example in gait.json (one trial, not a mean). The sound leg stands longer and catches up, the trunk pitches forward, the arms go out: assumed, timed by the events in the table"""
    c = table("stumble"); w = table("level_1.25"); T = c["stride_s"]; n = int(round(T * fps)); g = np.linspace(0, 1, 101); k = np.arange(-6, 7); f = lambda y: (lambda q: np.interp(q, g * 2, y)); soft = lambda x: x * x * (3 - 2 * x); knee, ank, hip = f(c["knee_deg"]), f(c["ankle_deg"]), f(c["hip_deg"]); ev = {a: b / 100 for a, b in c["events_pct_of_normal_stride"].items()}; trip, land, off = ev["trip"], ev["recovery_contact"], ev["recovery_toe_off"]
    tk, tl, tf = (lambda name: (lambda r: np.interp(r % 1, g, w[name])))("knee_deg"), (lambda name: (lambda r: np.interp(r % 1, g, w[name])))("shank_lean_deg"), (lambda name: (lambda r: np.interp(r % 1, g, w[name])))("foot_pitch_deg"); flat = np.median([tf(q) for q in np.linspace(.15, .28, 14)]); tilt = np.mean([w["hip_deg"][i] - (w["knee_deg"][i] - w["shank_lean_deg"][i]) for i in range(100)]); zero = np.median([ank(q) + knee(q) - (hip(q) - tilt) for q in np.linspace(.15, .28, 14)])
    left = lambda q: np.interp(q, [0, .5, land, land + (off - land) * .82, 2.], [.5, 1., 1.5, 2., 2. + (2 - land - (off - land) * .82)]); right = lambda q: np.interp(q, [0, .61, land - 1e-6, land, off, 2.], [0, .61, .9999, 1., 1.61, 1.99]); poses, ph = [], []
    for q in np.arange(n + 1) / n * 2:
        l = left(q); u = max(0., q - trip); shock = 0. if u == 0 else (1 - np.exp(-u / .10)) * np.exp(-u / .42) * 1.65; v = 2 * np.pi * q
        a = dict(trunk=3.5 + 17 * shock, pelvis_turn=4 * np.cos(v), trunk_turn=-9 * np.cos(v), pelvis_side=2 * np.sin(v), trunk_side=1.5 * np.sin(v) - 3 * shock, head=-13 - 3 * shock, head_turn=3 * np.cos(v)); kl = float(tk(l)); a |= dict(knee_R=max(0., float(knee(q))), hip_R=float(hip(q)) - tilt, ankle_R=float(ank(q)) - zero, knee_L=max(0., kl) + 10 * shock, hip_L=kl - float(tl(l)) + 5 * shock, ankle_L=float(tf(l)) - flat + float(tl(l)) + 5 * shock); r = l % 1; a["toes_L"] = float(np.clip(-(float(tf(l)) - flat) - 4, 0, 32) * bend(r))
        for sd, r in (("R", q), ("L", l)): a |= {"shoulder_" + sd: -3 - 11 * np.cos(2 * np.pi * (r - .03)) * (1 - .6 * min(1, shock)) + 26 * shock, "elbow_" + sd: 17 - 6 * np.cos(2 * np.pi * (r - .1)) + 34 * shock, "shoulder_out_" + sd: ARM + 27 * shock, "hip_out_" + sd: NARROW[sd], "grip_" + sd: dict(R=.38, L=.29)[sd] - .34 * min(1, shock)}
        poses.append(a); ph.append((float(right(q)), float(l)))
    return carry(P, poses, ph, n, fps, k, T, "stumble", c["speed_mps"], False)
SOURCE = dict(walk="published gait, not our walker: hip, knee and ankle from analysis/gait/gait.json at 1.25 m/s, sound leg half a stride later (assumed), trunk and arms assumed. To set his feet on the floor the sound hip leaves the published table by up to 7.3 degrees, the sound knee by 6.4, the sound ankle by 3.4 and the hip on the machine's side by 3.6; the machine's knee and ankle do not", stumble="published gait, not our walker: one example trip from analysis/gait/gait.json for the artificial leg; sound leg, trunk and arms assumed. To set his feet on the floor the sound hip leaves its curve by up to 9.3 degrees, the sound knee by 4.1, the sound ankle by 5.2 and the hip on the machine's side by 2.1; the machine's ankle is held at its stop of 20 degrees where the example goes 17 further")
def landing(P, poses, fps=60):
    """a hand that would go into the floor bends and turns at the wrist instead, and opens. For every picture the bend (75 back to 65 in) and the turn of the palm (-50 to 100) are chosen from a grid so that the whole row costs least: depth in the floor first, then haste, then distance from how the hand hangs. Assumed, not computed by the walker. A person's limits: assumed"""
    from person import skin
    B = np.arange(-75, 66, 10.); T = np.arange(-50, 101, 15.); grid = [(b, t) for b in B for t in T]; G = np.array(grid); I = np.eye(4); out = [dict(a) for a in poses]
    for s in "LR":
        w = P.W[:, [i for i, n in enumerate(P.names) if n.endswith("." + s) and n.startswith(("hand", *rig.FING))]].sum(1); q = np.where(w > .95)[0][::6]; loc = []
        for b, t in grid:
            m = rig.solve({"wrist_" + s: b, "palm_" + s: t, "grip_" + s: .12}, P.H, P.C); X = skin(P.V[q], P.W[q], np.stack([m[n] for n in P.names])); loc.append((np.c_[X, np.ones(len(X))] @ np.linalg.inv(m["forearm." + s]).T)[:, :3])
        loc = np.array(loc); F = [rig.solve({k: v for k, v in a.items() if k not in ("travel", "sole")}, P.H, P.C)["forearm." + s] for a in poses]; low = np.array([(loc @ m[2, :3] + m[2, 3]).min(1) for m in F])          # picture x choice, metres
        if low.min() > .25: continue
        rest = ((G - [7, 22]) / 60.) ** 2 @ [1, 1]; cost = (np.minimum(0, low - .002) / .004) ** 2 + .05 * rest; step = (((G[:, None] - G[None]) / (420. / fps)) ** 2).sum(2) * .6; D = cost[0] + 1e3 * (rest - rest.min()); back = []      # 420 degrees a second is quick for a wrist, not impossible
        for c in cost[1:]: E = D[:, None] + step; back.append(E.argmin(0)); D = E.min(0) + c
        k = [int(D.argmin())]
        for b in back[::-1]: k.append(int(b[k[-1]]))
        Y = G[k[::-1]]; ker = np.hanning(9)[1:-1]; ker /= ker.sum(); Y = np.stack([np.convolve(np.pad(y, 3, "edge"), ker, "valid") for y in Y.T], 1); near = np.convolve(np.pad((low.min(1) < .25).astype(float), 12, "edge"), np.ones(25) / 25, "valid")
        for a, (b, t), n in zip(out, Y, near): g = a.get("grip_" + s, .4); a |= {"wrist_" + s: 7 + (float(b) - 7) * n, "palm_" + s: 22 + (float(t) - 22) * n, "grip_" + s: g + (.12 - g) * n}
    return out
def load(P, path):
    """a motion computed elsewhere. JSON: {"source": "one line for the caption", "fps": 60, "angles": {"hip_L": [degrees, one for each picture; L is the machine's side], "knee_L": [...], ...}, "root": [[x, y, z], ...], "travel": [...]}
    angle names, signs and zero as in README.md; a missing sound leg, trunk or arm is an error for the legs and zero (arms: assumed swing) for the rest. root: how far the pelvis is moved from where it stands in the rest pose, metres, x forward, without the forward travel; travel: how far he has walked, metres. sole_m (may be left out): where the lower sole is over the ground in the walker's own model, metres; what is negative there is the give of its shoe and is lifted out. Without root the height comes from the lower sole"""
    j = json.load(open(path)); flip = lambda k: k[:-1] + dict(L="R", R="L")[k[-1]] if k.endswith(("_L", "_R")) else k; a = {flip(k): [-x for x in v] if k.endswith(("_side", "_turn")) else v for k, v in j["angles"].items()}      # in the file L is the machine's side, as he wears it; in here it is R (person.py, SHOW)
    n = len(a["hip_R"]); need = ["hip_R", "knee_R", "ankle_R", "hip_L", "knee_L", "ankle_L"]; bad = [k for k in need if len(a.get(k, [])) != n] + [k for k in a if k not in rig.ANGLES]
    if bad: raise ValueError("%s: missing, uneven or unknown angles: %s" % (path, bad))
    out = [{k: float(v[i]) for k, v in a.items()} for i in range(n)]; tr = j.get("travel") or [0.] * n
    for i, q in enumerate(out):
        for s, o in (("R", "L"), ("L", "R")): q.setdefault("shoulder_" + s, -3 + .5 * (q["hip_" + o] - 5)); q.setdefault("elbow_" + s, 17 + .25 * (q["hip_" + o] - 5)); q.setdefault("shoulder_out_" + s, ARM); q.setdefault("grip_" + s, dict(R=.38, L=.29)[s]); q.setdefault("hip_out_" + s, NARROW[s])
        if j.get("root"): q["root"] = tuple(float(v) * k for v, k in zip(j["root"][i], (1, -1, 1))); give = min(0., float(j["sole_m"][i])) if j.get("sole_m") else 0.; q["root"] = (*q["root"][:2], q["root"][2] - give)
        else: M = rig.world(rig.local(q, P.C), P.H); q["root"] = (0., 0., -min(rig.low(M, P.H, "L"), rig.low(M, P.H, "R")))
        if "toes_L" not in a:                                    # the sole bends at the ball when the heel leaves the ground: assumed
            M = rig.world(rig.local(q, P.C), P.H, q["root"]); d = M["foot.L"][:3, 0]; q["toes_L"] = float(np.clip(np.degrees(np.arcsin(-d[2])) - 4, 0, 32)) if (M["foot.L"] @ np.r_[P.H["toes.L"], 1])[2] < .07 else 0.
        q["travel"] = float(tr[i])
    M = [rig.world(rig.local(q, P.C), P.H, q["root"]) for q in out]; z = np.array([min(rig.low(m, P.H, "L"), rig.low(m, P.H, "R")) for m in M]) * 1000;
    if j.get("sole_m"):                                        # while the walker says that a sole carries, this body's sole is on the ground too (his legs differ by a few millimetres): the rest is taken off softly
        on = np.array(j["sole_m"]) <= 0; k = np.exp(-.5 * (np.arange(-9, 10) / 3.) ** 2); w = np.convolve(np.pad(on * 1., 9, "edge"), k, "valid"); fix = np.convolve(np.pad(np.where(on, z, 0.), 9, "edge"), k, "valid") / np.maximum(w, 1e-6) / 1000; z = z - 1000 * fix
        for q, d in zip(out, fix): q["root"] = (*q["root"][:2], q["root"][2] - float(d))
        print("  set down by %.0f to %.0f mm" % (1000 * fix.min(), 1000 * fix.max()))
    print("%s: the lower sole is between %.0f and %.0f mm over the ground, middle %.0f" % (path, z.min(), z.max(), np.median(z)))
    fell = any("hand" in str(t.get("part")) for t in j.get("touches_ground") or [])
    if fell: out = landing(P, out, float(j["fps"]))
    made_up = [k for k in ("toes_L", "hip_out_L", "trunk", "trunk_turn", "pelvis_turn", "shoulder_R") if k not in a] + ["wrists and fingers on landing"] * fell; return out, float(j["fps"]), j["source"] + ("; the give of the sole (up to %.0f mm) is taken out" % (-1000 * min(j["sole_m"])) if j.get("sole_m") else "") + ("; assumed: " + ", ".join(made_up) if made_up else "")
def named(P, n):
    if n == "walk": return walk(P, strides=2.), 60, n
    if n == "stumble": return stumble(P), 60, n
    w, fps, _ = load(P, n); return w, fps, os.path.splitext(os.path.basename(n))[0]
