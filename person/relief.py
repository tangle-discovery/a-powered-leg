"""WHAT LIES UNDER THE SKIN: tendons, veins, knuckles, folds and creases of hand and forearm, shin, calf tendon and veins of the sound leg, drawn as pictures (numpy only) and laid on the skin by look.skin.
MakeHuman's body is smooth, its points 1 to 2 cm apart. Everything here is drawn by hand after an anatomy's rules of where things run; it copies nobody's hand or leg. Heights in mm outwards from the skin, tones 0 to 1.
Only drawn: the cloth, the angles and the joints know nothing of it."""
import numpy as np
S = lambda x, a, b: (lambda t: t * t * (3 - 2 * t))(np.clip((np.asarray(x, float) - a) / (b - a), 0, 1))
def noise(shape, cell, rng, oct=3, wrap=False):
    """smooth noise without a grain, about -1 to 1; cell in points (down, across). It meets itself at the edges, so wrap needs nothing more"""
    c = np.array([cell, cell] if np.isscalar(cell) else cell, float); fy, fx = np.fft.fftfreq(shape[0])[:, None], np.fft.rfftfreq(shape[1])[None]; w = np.fft.rfft2(rng.normal(size=shape)); g = 0.
    for k in range(oct): r2 = (fy * c[0]) ** 2 + (fx * c[1]) ** 2; g = g + .5 ** k * np.sqrt(c[0] * c[1]) * np.exp(-r2 * 2.6 / 4 ** k) / 2 ** k
    out = np.fft.irfft2(w * g, shape); return out / (out.std() * 2.)
class Map:
    """a picture over a flat piece, x across and y up, both in mm; turn: x goes round and meets itself (then x is given in mm too)"""
    def __init__(s, x0, x1, y0, y1, res, seed, turn=False):
        s.x = np.arange(x0 + res / 2, x1, res); s.y = np.arange(y0 + res / 2, y1, res); s.X, s.Y = np.meshgrid(s.x, s.y); s.res, s.rng, s.turn, s.wide = res, np.random.default_rng(seed), turn, x1 - x0; s.at = {}
    def layer(s, n): return s.at.setdefault(n, np.zeros(s.X.shape, "f4"))
    def curve(s, P, n=90, shake=0.):
        """a smooth way through a few points, with a little unsteadiness"""
        P = np.asarray(P, float); t = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; q = np.linspace(0, t[-1], n); out = np.zeros((n, 2)); m = np.gradient(P, t, axis=0); i = np.clip(np.searchsorted(t, q, side="right") - 1, 0, len(P) - 2); h = (t[i + 1] - t[i])[:, None]; f = ((q - t[i])[:, None]) / h
        out = (2 * f ** 3 - 3 * f ** 2 + 1) * P[i] + (f ** 3 - 2 * f ** 2 + f) * h * m[i] + (-2 * f ** 3 + 3 * f ** 2) * P[i + 1] + (f ** 3 - f ** 2) * h * m[i + 1]
        if shake:
            for k in (5, 9, 17): out += shake * (5. / k) * np.sin(np.linspace(0, k, n)[:, None] * 1.9 + s.rng.uniform(0, 6.28, 2)) * s.rng.uniform(.5, 1, 2)
        return out
    def near(s, P, r):
        """distance to the way P and how far along it, 0 to 1, for the piece of the picture within r"""
        P = np.asarray(P, float); x0, y0 = P.min(0) - r; x1, y1 = P.max(0) + r; out = []
        for sh in ((-s.wide, 0, s.wide) if s.turn else (0,)):
            i0, i1 = np.searchsorted(s.y, [y0, y1]); j0, j1 = np.searchsorted(s.x, [x0 + sh, x1 + sh])
            if i1 <= i0 or j1 <= j0: continue
            k = (slice(i0, i1), slice(j0, j1)); X, Y = s.X[k] - sh, s.Y[k]; best = np.full(X.shape, 1e9); at = np.zeros(X.shape); n = len(P) - 1
            for q in range(n):
                a, d = P[q], P[q + 1] - P[q]; L = d @ d + 1e-12; t = np.clip(((X - a[0]) * d[0] + (Y - a[1]) * d[1]) / L, 0, 1); e = (X - a[0] - t * d[0]) ** 2 + (Y - a[1] - t * d[1]) ** 2; m = e < best; best[m] = e[m]; at[m] = (q + t[m]) / n
            out.append((k, np.sqrt(best), at))
        return out
    def ridge(s, name, P, wide, amp, ends=.12, power=2., top=False, uneven=0.):
        """a cord (amp > 0) or a groove along P; it fades out at both ends"""
        for k, d, t in s.near(P, 3.2 * wide):
            g = amp * np.exp(-(d / wide) ** power) * np.clip(np.minimum(t, 1 - t) / max(ends, 1e-6), 0, 1) ** .7
            if uneven: g = g * (1 + uneven * np.sin(t * 23 + s.rng.uniform(0, 6)) * np.sin(t * 9 + s.rng.uniform(0, 6)))
            L = s.layer(name); L[k] = np.maximum(L[k], g) if top else L[k] + g
    def bump(s, name, c, r, amp, turn=0., power=1.):
        t = np.radians(turn); r = (r, r) if np.isscalar(r) else r
        for sh in ((-s.wide, 0, s.wide) if s.turn else (0,)):
            x, y = s.X - c[0] - sh, s.Y - c[1]; a, b = x * np.cos(t) + y * np.sin(t), -x * np.sin(t) + y * np.cos(t); s.layer(name)[:] += amp * np.exp(-((a / r[0]) ** 2 + (b / r[1]) ** 2) ** power)
# ---------------------------------------------------------------- hand and forearm
HX, HY = (-80., 90.), (-190., 215.)                             # mm from the wrist: across towards the index finger, along the middle finger
def frame(H, s):
    """the flat hand's own axes in the rest pose: across, along, out of its back"""
    u = lambda v: v / np.linalg.norm(v); o = H["hand" + s]; al = u(H["middle1" + s] - o); ac = u(H["index1" + s] - H["little1" + s]); up = u(np.cross(ac, al)) * (1 if s == ".L" else -1); ac = np.cross(al, up) * (1 if s == ".L" else -1); return o, np.stack([ac, al, up])
def hand(H, s, res=.25):
    """back: height, vein, red, fold;  palm: height, red"""
    o, R = frame(H, s); at = lambda b: ((H[b + s] - o) @ R.T * 1000)[:2]; M = Map(*HX, *HY, res, 31 if s == ".L" else 47); g = M.rng; four = ("index", "middle", "ring", "little"); K = {f: at(f + "1") for f in four}; X, Y = M.X, M.Y
    root = dict(index=(7., 2.), middle=(2., 1.), ring=(-4., 1.), little=(-11., 1.)); kn = {f: K[f] + [0, -4.] for f in four}
    for i, f in enumerate(four):                                # the stretching tendons fan out from the wrist to the knuckles, and the hand sinks in between them
        a, b = np.array(root[f]), kn[f]; way = M.curve([a, a * .55 + b * .45 + [(-1.5, .5, 1., 2.)[i], 0], b + [0, -5]], shake=1.1); M.ridge("h", way, 2.5, (.50, .52, .52, .40)[i], ends=.50, uneven=.6); M.ridge("h", way, 5.0, .55, ends=.3)
        M.bump("h", kn[f], (8.2, 8.8), (2.1, 2.6, 2.2, 1.8)[i], power=1.15); M.bump("red", kn[f], (9., 8.), .62)
        for q in range(5): M.ridge("fold", M.curve([kn[f] + [-6 + g.normal(0, 1), -5 + 2.6 * q + g.normal(0, .5)], kn[f] + [0, -4.2 + 2.6 * q + g.normal(0, .5)], kn[f] + [6 + g.normal(0, 1), -5 + 2.6 * q + g.normal(0, .6)]], 40, .25), .38, g.uniform(.22, .5), ends=.3, top=True)
    for f, q in zip(four[:-1], four[1:]):
        a, b = kn[f], kn[q]; m = (a + b) / 2; r = (np.array(root[f]) + root[q]) / 2; M.ridge("h", M.curve([m * .97 + r * .03, m * .62 + r * .38, m * .30 + r * .70]), 5.2, -1.15, ends=.25); M.bump("h", m + [0, 5], (4.2, 9.), -2.0, power=1.2)
    t1, t2, t3 = at("thumb1"), at("thumb2"), at("thumb3"); M.ridge("h", M.curve([(20., -6.), (27., 14.), t1 + [2, -2], t2 + [-2, 3]]), 2.1, 1.15, ends=.2); M.bump("h", (17., 16.), (6., 9.), -1.4, turn=-15); M.bump("h", (36., 72.), (11., 19.), 1.9, turn=28); M.bump("h", (-17., -14.), (7., 8.), 2.4)            # the thumb's long tendon and the hollow beside it; the muscle between thumb and index finger; the ulna's head
    v = (([(-33, 88), (-31, 72), (-25, 58), (-27, 42), (-21, 26), (-19, 8), (-23, -12), (-20, -40), (-10, -72), (-12, -110), (-2, -150), (2, -188)], 1.55, 1.), ([(-11, 92), (-14, 80), (-22, 69), (-26, 58)], 1.25, .85), ([(15, 95), (11, 82), (4, 71), (-7, 62), (-17, 55), (-25, 50)], 1.35, .9), ([(42, 92), (37, 74), (30, 60), (25, 44), (27, 22), (24, 4), (26, -22), (22, -52), (25, -90), (18, -130), (22, -188)], 1.65, 1.), ([(5, 71), (11, 60), (20, 52), (26, 42)], 1.1, .7), ([(-20, 24), (-9, 14), (4, 8), (15, -2), (25, -12)], 1.2, .7), ([(-10, -72), (2, -84), (12, -102), (19, -124)], 1.3, .75), ([(-51, 92), (-46, 76), (-38, 62), (-29, 50)], 1.1, .65))
    for P, w, a in v:                                           # veins cross over the tendons, join, and change their thickness
        way = M.curve(np.array(P, float) + g.normal(0, 1.1, (len(P), 2)), 34 * len(P), .55); M.ridge("v", way, w * 1.45, a * (.55 + .45 * S(np.array(P)[:, 1].mean(), -60, 20)), ends=.05, top=True, uneven=.35); M.ridge("tint", way, w * 2.2, a, ends=.04, top=True)
    M.layer("h")[:] += .68 * M.layer("v") * np.clip(.75 + .55 * noise(X.shape, 30 / res, g, 2), .1, 1.2)
    for f in four:                                              # folds over the two finger joints: a whorl of rings over the first, straight ones over the second
        for j, a0, wide in ((2, 7.4, 1.), (3, 5.2, .72)):
            c, d = at(f + str(j)), at(f + str(j)) - at(f + str(j - 1)); d = d / np.linalg.norm(d); e = np.array([d[1], -d[0]]); M.bump("h", c, (6.5, 5.5), .75 * wide, turn=np.degrees(np.arctan2(-d[0], d[1]))); M.bump("red", c, (8., 8.), .60 * wide)
            for r in np.arange(-3, 3.6, 1.) * (1.75 if j == 2 else 1.45):
                r += g.normal(0, .22); b = np.linspace(-1, 1, 9)[:, None] * a0 * g.uniform(.72, 1.); bow = r * np.cos(b / a0 * (1.25 if j == 2 else .6)) + g.normal(0, .12, b.shape); M.ridge("fold", M.curve(c + b * e + bow * d, 50, .18), .50 * (.8 if j == 3 else 1), g.uniform(.55, 1.), ends=.30, top=True)
        c = at(f + "2"); d = c - K[f]; L = np.linalg.norm(d); M.bump("red", K[f] + d * .5, (7., 9.), .18)
    for j, b in ((t2, t1), (t3, t2)):
        d = (j - b) / np.linalg.norm(j - b); e = np.array([d[1], -d[0]]); M.bump("red", j, 9., .5)
        for r in np.arange(-3, 3.6, 1.) * 1.7: q = np.linspace(-1, 1, 7)[:, None] * 8.5; M.ridge("fold", M.curve(j + q * e + (r + g.normal(0, .3)) * np.cos(q / 9.) * d, 40, .2), .5, g.uniform(.45, .9), ends=.3, top=True)
    for y in (-3., 2.5, 7.5): M.ridge("fold", M.curve([(-24, y + g.normal(0, 1)), (-8, y + 1.5), (8, y + 1), (24, y + g.normal(0, 1))], 60, .5), .55, g.uniform(.2, .38), ends=.35, top=True)      # the wrist, bent back a little
    M.layer("h")[:] += -.42 * M.layer("fold") + .28 * noise(X.shape, 17 / res, g, 3); M.layer("red")[:] = np.clip(M.layer("red") * (.8 + .3 * noise(X.shape, 5 / res, g, 3)) + .16 * S(Y, -10, 40) + .16 * noise(X.shape, 14 / res, g, 3), 0, 1)
    # the palm
    P = M.layer("p"); red = M.layer("pr"); line = lambda q, w, a, e=.18: (M.ridge("pl", M.curve(np.array(q, float) + g.normal(0, .5, (len(q), 2)), 80, .35), w, a, ends=e, top=True))
    line([(33, 78), (17, 72), (6, 55), (3, 36), (8, 15)], .75, 1.); line([(34, 80), (15, 76), (-8, 66), (-28, 52), (-37, 44)], .65, .85); line([(-47, 74), (-28, 80), (-6, 88), (9, 104)], .70, .92); line([(-2, 28), (1, 52), (-3, 76), (-4, 100)], .5, .35)      # the four long lines
    for q in range(16): c = np.array([g.uniform(-34, 24), g.uniform(18, 98)]); a = g.normal(1.9, .8); d = np.array([np.cos(a), np.sin(a)]) * g.uniform(6, 15); line([c - d, c + g.normal(0, 1.2, 2), c + d], .34, g.uniform(.16, .40), .4)
    for y, a in ((-6., .7), (1., .95), (6., .5)): line([(-26, y + 1), (-8, y - 1), (10, y - .5), (27, y + 1.5)], .6, a, .1)
    for f in four:
        d = at(f + "2") - K[f]; d = d / np.linalg.norm(d); e = np.array([d[1], -d[0]])
        for c, off in ((K[f] + d * 8, (-1.4, 1.4)), (at(f + "2") + d, (-1.6, .3, 2.)), (at(f + "3"), (-.5, 1.4))):
            for r in off: q = np.linspace(-1, 1, 5)[:, None] * 8.8; line(c + q * e + r * d - .10 * np.abs(q) * d, .55, g.uniform(.6, 1.), .12)
        for j, k in (("1", "2"), ("2", "3")): m = (at(f + j) + at(f + k)) / 2 + d * (5 if j == "1" else 1); M.bump("p", m, (6.5, 8.), 1.1); M.bump("pr", m, (6., 8.), .35)
        tip = at(f + "3") + d * 14; M.bump("pr", tip, 9., .65)
    M.bump("p", (31., 34.), (15., 24.), 2.4, turn=-28); M.bump("p", (-30., 40.), (12., 27.), 1.9, turn=6); M.bump("p", (-2., 54.), (15., 19.), -1.8); [M.bump("p", K[f] + [0, -7], (8., 7.), 1.3) for f in four]
    M.bump("pr", (31., 34.), (15., 24.), .48, turn=-28); M.bump("pr", (-30., 40.), (12., 27.), .50, turn=6); [M.bump("pr", K[f] + [0, -8], (9., 8.), .5) for f in four]
    for x, a, e in ((-3., .75, -66), (6., 1.05, -92)): M.ridge("p", M.curve([(x * 1.0, 4), (x * 1.05, -22), (x * .7, e * .6), (x * .3 - 1, e)], shake=.5), 2.7, a, ends=.45)      # two tendons that stand out under the wrist
    for Q in ([(-14, 4), (-15, -30), (-9, -70), (-17, -120), (-8, -186)], [(17, 2), (15, -34), (20, -80), (11, -125), (16, -186)], [(-9, -70), (3, -92), (12, -124)]): way = M.curve(np.array(Q, float) + g.normal(0, 1., (len(Q), 2)), 130, .6); M.ridge("p", way, 2.1, .30, ends=.12, uneven=.6); M.ridge("ptint", way, 3.0, .8, ends=.1, top=True)
    P += -.60 * M.layer("pl") * np.clip(.62 + .6 * noise(X.shape, 11 / res, g, 3), .12, 1.) + .30 * noise(X.shape, 13 / res, g, 3); red += .22 * noise(X.shape, 6 / res, g, 4) + .10; M.at["pr"] = np.clip(red, 0, 1); return M.at
# ---------------------------------------------------------------- the sound leg from the sock to the hem
LZ = (180., 800.); ROUND = 360.                                  # mm of height in the rest pose; round the leg one mm stands for one degree: 0 in front, 90 on the inner side, 180 behind
def leg(knee=525., res=.5):
    M = Map(-180., 180., *LZ, res, 71, turn=True); g = M.rng; X, Y = M.X, M.Y; k = knee
    M.ridge("h", M.curve([(-4, k - 62), (4, k - 130), (12, k - 200), (18, k - 280), (20, k - 340)], shake=.6), 5.5, 1.9, ends=.12); M.ridge("h", M.curve([(24, k - 60), (30, k - 130), (36, k - 200), (40, k - 270)]), 15., -1.5, ends=.2); M.ridge("h", M.curve([(58, k - 45), (62, k - 130), (68, k - 200), (76, k - 280)], shake=1.), 5., -1.1, ends=.2)      # the edge of the shin, its flat inner side, and the furrow where the calf begins
    M.ridge("h", M.curve([(-52, k - 60), (-62, k - 150), (-80, k - 230), (-96, k - 320)], shake=1.), 7., -1.0, ends=.2)
    a = np.abs(np.angle(np.exp(1j * np.radians(X - 180)))) * 180 / np.pi; inner = np.exp(-((X - 128) / 36.) ** 2); outer = np.exp(-((X + 134) / 34.) ** 2); low = k - 178 - 26 * np.exp(-((X - 132) / 24.) ** 2) + 22 * np.exp(-(a / 13.) ** 2) - 6 * outer      # the calf's two heads end in two bows, the inner one lower, with a notch between
    M.layer("h")[:] += (2.6 * S(Y - low, -16, 24) * S(Y, k + 10, k - 60) - 1.3 * np.exp(-((Y - low + 20) / 20) ** 2)) * np.clip(inner + outer + np.exp(-(a / 26.) ** 2), 0, 1); M.ridge("h", M.curve([(180, k - 40), (180, k - 170)]), 7., -1.1, ends=.3)
    M.layer("h")[:] += S(Y, k - 170, k - 260) * (2.7 * np.exp(-(a / 13.) ** 2) - 2.6 * np.exp(-((a - 42) / 17.) ** 2))              # the heel's tendon and the hollows beside it
    M.bump("h", (47, k + 52), (19., 30.), 2.6); M.ridge("h", M.curve([(98, k + 20), (84, k + 90), (66, k + 170), (48, k + 260)]), 9., -1.5, ends=.15); M.ridge("h", M.curve([(150, k + 6), (152, k + 80), (146, k + 180)]), 8., 1.2, ends=.25); M.ridge("h", M.curve([(-70, k + 10), (-76, k + 120), (-72, k + 250)]), 9., -1.3, ends=.15)      # thigh: the drop-shaped muscle, the furrow on the inner side, the hamstring, the outer band
    veins = (([(70, 180), (66, 215), (59, 262), (67, 305), (62, 345), (76, 392), (88, 432), (97, 470), (112, 512), (116, 548), (102, 600), (93, 660), (84, 730), (70, 795)], 2.2, 1.), ([(62, 345), (47, 368), (41, 400), (28, 424)], 1.6, .75), ([(76, 392), (92, 378), (104, 350), (121, 330)], 1.7, .85), ([(104, 350), (99, 322), (108, 296)], 1.6, .22), ([(88, 432), (74, 452), (70, 480)], 1.3, .6), ([(165, 200), (170, 280), (-176, 350), (-170, 420), (-176, 480)], 2., .75), ([(-60, 210), (-52, 262), (-66, 310), (-58, 352), (-74, 398)], 1.7, .8), ([(-52, 262), (-34, 286), (-29, 318)], 1.3, .6), ([(102, 600), (120, 622), (131, 660)], 1.5, .6))
    for P, w, a_ in veins:
        P = np.array(P, float); P[:, 0] = np.degrees(np.unwrap(np.radians(P[:, 0]))); way = M.curve(P + g.normal(0, 1.6, P.shape), 26 * len(P), 1.1); M.ridge("v", way, w, a_, ends=.06, top=True, uneven=.4); M.ridge("tint", way, 2.1 * w, a_, ends=.05, top=True)
    deep = .10 + .90 * S(Y, k + 5, k - 70); broken = np.clip(.5 + 1.1 * noise(X.shape, (34 / res, 26 / res), g, 3, True), 0, 1.1); M.layer("tint")[:] *= deep * (.25 + .75 * broken); M.layer("h")[:] += .46 * M.layer("v") * deep * broken      # here and there a vein goes deeper and only its colour is left
    M.layer("h")[:] += .55 * noise(X.shape, 38 / res, g, 3, True) + .16 * noise(X.shape, 9 / res, g, 2, True)
    tone = .50 * noise(X.shape, 46 / res, g, 4, True) + .32 * noise(X.shape, 11 / res, g, 4, True); M.at["tone"] = np.clip(.5 + .5 * tone, 0, 1)       # redder and paler places, large and small
    for c, r, a_ in (((31, 402), 2.6, .8), ((52, 318), 1.7, .7), ((83, 447), 2.0, .55), ((18, 361), 1.5, .8), ((96, 574), 2.1, .5), ((-24, 420), 2.4, .8)): M.bump("spot", c, r, a_, power=1.4); M.bump("tint2", c, 2.6 * r, .35)      # insect bites and small scabs
    M.ridge("scar", M.curve([(35, 377), (39, 388), (40, 399)], 30, .3), .9, 1., ends=.25); M.ridge("scar", M.curve([(24, 441), (29, 437), (36, 436)], 30, .3), .7, .8, ends=.25); M.layer("h")[:] += .35 * M.layer("scar") + .5 * M.layer("spot")
    M.layer("h")[:] += 1.0 * np.exp(-((Y - 282) / 7.) ** 2) - .5 * np.exp(-((Y - 268) / 6.) ** 2); M.layer("press")[:] = np.exp(-((Y - 274) / 6.) ** 2) * (.6 + .4 * np.sin(np.radians(X) * 75 / 1.))              # the sock's band presses in, and the skin swells a little over it
    return M.at
if __name__ == "__main__":
    import sys, rig; from PIL import Image
    Z = np.load(rig.HERE + "/src/body.npz"); H, C = rig.constants(dict(zip([str(x) for x in Z["jn"]], Z["jp"].astype("f8")))); A, B = hand(H, ".L"), leg(); f = lambda a, lo, hi: np.clip((a[::-1] - lo) / (hi - lo) * 255, 0, 255).astype("u1")
    def lit(h, res): gy, gx = np.gradient(h, res); n = 1 / np.sqrt(1 + gx * gx + gy * gy); return np.clip((-.5 * gx * n + .5 * gy * n * -1 + .7 * n), 0, 1)
    Image.fromarray(np.concatenate([f(lit(A["h"], .25), 0, 1), f(A["tint"], 0, 1), f(A["red"], 0, 1), f(lit(A["p"], .25), 0, 1), f(A["pr"], 0, 1)], 1)).resize((1700, 810)).save(sys.argv[1] + "/hand_map.png"); Image.fromarray(np.concatenate([f(lit(B["h"], .5), 0, 1), f(B["tint"], 0, 1), f(B["tone"], 0, 1)], 1)).save(sys.argv[1] + "/leg_map.png"); print({k: (float(v.min()), float(v.max())) for k, v in A.items()}, {k: (float(v.min()), float(v.max())) for k, v in B.items()})
