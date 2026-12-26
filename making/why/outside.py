"""python making/why/outside.py [name ..]    sentences on the pieces a visitor takes off first, tried on the drawn solids: with the piece in place and without it."""
import sys
from solids import *
_ = {}
def S(*m):
    if m not in _: _[m] = Solids(*m)
    return _[m]
def first_turn(A, B, p, ax, most, step=.5, least=.3):
    for d in np.arange(step, most + .01, step):
        if turn(A, B, p, ax, d, step=d)[0] > least: return round(float(d), 1)
    return None
def heel_bar():
    """the sole's heel pulled down, turning about the toe hook"""
    f = S("foot"); sole = f.group("foot/outsole", "foot/midsole", "foot/sole_plate"); print("pieces:", {k: np.round(np.vstack([np.array(a.bounding_box()).reshape(2, 3) for a in f[k]]).min(0), 0).tolist() + np.round(np.vstack([np.array(a.bounding_box()).reshape(2, 3) for a in f[k]]).max(0), 0).tolist() for k in ("foot/outsole", "foot/midsole", "foot/sole_plate", "foot/heel_bar", "foot/heel_bar_screw", "foot/heel_skirt")})
    v = np.vstack([np.asarray(a.to_mesh().vert_properties)[:, :3] for a in f["foot/foot_ply_long"]]); toe = np.array([v[:, 0].max(), 0, v[v[:, 0] > v[:, 0].max() - 2, 2].mean()]); print("tip of the blade under the hook:", np.round(toe, 1))
    hard = {k: v for k, v in f.items() if k not in ("foot/outsole", "foot/midsole", "foot/sole_plate", "foot/heel_skirt", "foot/label", "foot/ball_liner", "foot/heel_bar", "foot/heel_bar_screw")}
    for name, g in (("with the bar screwed to it", sole + f.group("foot/heel_bar", "foot/heel_bar_screw")), ("without the bar", sole)):
        print("heel of the sole turned down about the toe,", name + ": shared volume with", {k: [round(turn(g, v, toe, [0, -1, 0], d, step=d)[0], 1) for d in (1, 2, 3)] for k, v in hard.items() if turn(g, v, toe, [0, -1, 0], 3, step=1)[0] > .3} or "nothing", "mm3 at 1, 2, 3 degrees")
    O = [s for s in json.load(open(R + "/order/foot.json"))["steps"]]; n = next(i for i, s in enumerate(O) if "bench:sole" in (s.get("add") or [])); print("what is put on after the sole:", [a for s in O[n + 1:] for a in s.get("add") or []], "of them screws:", len(f["foot/heel_bar_screw"]))
def cuff():
    """from each screw head and from the load cell, level rays all round: does the cuff stand before them?"""
    s = S("socket", "knee"); c = s["socket/cuff"]
    for n in ("socket/set_screw", "socket/load_cell", "socket/pinch_bolt"):
        if n not in s: continue
        for a in s[n]:
            b = np.array(a.bounding_box()); m = (b[:3] + b[3:]) / 2; hit = 0; N = 72
            for q in range(N):
                w = 2 * np.pi * q / N; d = np.array([np.cos(w), np.sin(w), 0]); e = m + 200 * d; rod = m3.Manifold.hull_points(np.array([m + x + y * t for t in (0, 1) for y in [200 * d] for x in ([.1, 0, 0], [-.1, 0, 0], [0, .1, 0], [0, -.1, 0], [0, 0, .1], [0, 0, -.1])])); hit += any((rod ^ k).volume() > 1e-4 for k in c if near(rod, k))
            print(n, np.round(m, 0).tolist(), f"covered by the cuff in {hit} of {N} level directions; without it 0")
def socket_frame():
    """the soft inner socket, liner and all that is left when the frame is taken away, lowered straight down"""
    s = S("socket", "knee"); L = s.group("socket/inner_socket"); d = np.array([0, 0, -1.])
    def drop(B):
        out = {}
        for k, v in B.items():
            for t in np.arange(0, 60.1, 1.):
                if bite([a.translate(d * t) for a in L], v) - bite(L, v) > 1.: out[k] = float(t); break
        return sorted(out.items(), key=lambda q: q[1])[:4]
    rest = {k: v for k, v in s.items() if k not in ("socket/inner_socket", "socket/liner_gel", "socket/liner_textile", "socket/liner_cap") and not k.startswith("socket/valve") and "label" not in k}
    print("inner socket lowered, frame there: first struck", drop(rest)); print("without the frame:", drop({k: v for k, v in rest.items() if k != "socket/frame"})); print("  gone with the frame, what hangs on it:", "seen by eye only")
def guards():
    """what of the frame a hand could touch from the side, and how far off the guard stands"""
    c, f = S("covers", "frame"), S("frame"); g = {k: v for k, v in c.items() if "guard" in k}; print({k: round(min(gap(v, f[x], 10) for x in f if "side" in x or "plate" in x or "frame" in x), 2) for k, v in g.items()}); print([k for k in f])
F = {k: v for k, v in list(globals().items()) if callable(v) and k in ("heel_bar", "cuff", "socket_frame", "guards")}
if __name__ == "__main__":
    for k, f in F.items():
        if len(sys.argv) < 2 or k in sys.argv[1:]: print("==", k, flush=True); f()
