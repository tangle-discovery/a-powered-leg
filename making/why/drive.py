"""python making/why/drive.py [name ..]     mistakes of the two drives tried on the drawn solids: each time the drawing as it is, and the same with the one piece taken out or turned. Forces and torques come in only as ways: what stops what. Lines beginning FALSE show a sentence the drawing contradicts.
Slides are followed in cuts through the screw's line (solids.free), turns on the whole solids (solids.turn)."""
import sys
from solids import *
KP, KA = np.array([-30., 0, 308.]), np.array([-.02018102, 0, .99979634])      # knee drive: its trunnion, and along the screw towards the nut (v2/layout.py K_TRUN, K_EYE)
AP, AA = np.array([-20., 0, 198.]), np.array([-.23822153, 0, -.97121084])     # ankle drive: A_TRUN, A_EYE
_ = {}
def S(*m):
    if m not in _: _[m] = Solids(*m)
    return _[m]
def pick(s, m, ids): return {f"{m}/{i}": s[f"{m}/{i}"] for i in ids.split()}
def slide(a, b, p, d, far, **k): t, x, y = free(a, b, p, d, far, **k); return f"free for {far} mm" if t is None else f"stops after {t} mm, {y.split('/')[1]} on {x.split('/')[1]}"
def spin(a, b, p, ax, most=30, step=2.):
    """first angle at which a, turned about the drive, bites into b, to the degree, both ways; None: never up to most"""
    out = []
    for s in (1, -1):
        hit = None
        for d in np.arange(step, most + .1, step):
            if turn(a, b, p, ax, s * d, step=d)[0] > .3: hit = d; break
        if hit:
            for d in np.arange(hit - step + .5, hit + .1, .5):
                if turn(a, b, p, ax, s * d, step=d)[0] > .3: hit = d; break
        out.append(hit)
    return out
def nut_missing():
    k = S("kdrive"); core = "screw disc_carrier disc_key disc_ring rear_sleeve"; still = pick(k, "kdrive", "hub hub_spacer washer_shaft bearing_shim pull_inner upper can brake_plate")
    print("screw pulled forward, lock nut there:", slide(pick(k, "kdrive", core + " lock_nut tab_washer taper_sleeve"), still, KP, KA, 8)); print("screw pulled forward, no lock nut:   ", slide(pick(k, "kdrive", core), still, KP, KA, 8))
    print("sleeve pushed back out of the hub, nut and washer there:", slide(pick(k, "kdrive", "taper_sleeve"), pick(k, "kdrive", "lock_nut tab_washer"), KP, -KA, 5), "| without:", slide(pick(k, "kdrive", "taper_sleeve"), pick(k, "kdrive", "hub"), KP, -KA, 5))
    brake()
def brake():
    k = S("kdrive"); print("brake's hub turned on the screw, degrees until its key blocks:", spin(k["kdrive/disc_carrier"], k["kdrive/disc_key"], KP, KA, 10, 1), "and the key in the screw:", spin(k["kdrive/disc_key"], k["kdrive/screw"], KP, KA, 10, 1), "| without the key:", spin(k["kdrive/disc_carrier"], k["kdrive/screw"], KP, KA, 90, 15))
def taper_missing():
    k = S("kdrive"); h, s = k["kdrive/hub"], k["kdrive/screw"]; print(f"hub to screw: gap {gap(h, s):.2f} mm; with the sleeve between: hub to sleeve {gap(h, k['kdrive/taper_sleeve']):.3f}, sleeve to screw {gap(k['kdrive/taper_sleeve'], s):.3f}"); print("hub turned on the bare screw, bites after:", spin(h, s, KP, KA, 90, 15), "; what else touches both hub and screw:", [n for n, v in k.items() if n.split("/")[1] not in ("hub", "screw", "taper_sleeve") and gap(v, h, .2) < .02 and gap(v, s, .2) < .02] or "nothing"); brake()
def brake_key_missing(): brake()
def cross_pin_missing():
    k = S("kdrive"); e = pick(k, "kdrive", "eye"); print("eye pulled out of the tube, pin there:", slide(e, pick(k, "kdrive", "push_tube eye_pin"), KP, KA, 15), "| no pin:", slide(e, pick(k, "kdrive", "push_tube"), KP, KA, 15)); print("eye pressed into the tube, no pin:", slide(e, pick(k, "kdrive", "push_tube"), KP, -KA, 15))
def stator_unglued():
    k = S("kdrive"); st = k.group("kdrive/lamination", "kdrive/stator_resin", "kdrive/coil"); hold = {n: v for n, v in k.items() if n.split("/")[1] in ("can", "upper", "flange_screw", "stator_spacer", "back_plate", "rear_cap", "brake_plate")}
    print("stator turned in its can by 30 degrees either way, bites after:", {n.split("/")[1]: spin(k.group("kdrive/lamination"), v, KP, KA, 30, 5) for n, v in hold.items()}); print("motor leads and what they pass through:", {n: [x for x in k if n != x and gap(k[n], k[x], .5) < .1][:8] for n in k if "lead" in n})
def springs_three():
    k = S("kdrive"); n, i = k["kdrive/brake_spring"], k["kdrive/brake_spring_inner"]; v = [round(a.volume(), 2) for a in n]; print(f"springs that press the brake: {len(n)} outer, {len(i)} inner, of one kind each (volumes {min(v)} to {max(v)} mm3); three nests of six gone: {(len(n) - 3) / len(n):.2f} of the force, and the brake's torque goes with it")
def ball_bearing_reversed():
    k = S("kdrive"); r = pick(k, "kdrive", "screw lock_nut tab_washer taper_sleeve hub hub_spacer back_iron washer_shaft bearing_shim pull_inner"); print("knee, balls and outer ring carry nothing, screw forward:", slide(r, pick(k, "kdrive", "upper"), KP, KA, 5)); print("  the same against the whole housing with the bearing's own rings:", slide(r, pick(k, "kdrive", "upper pull_outer bearing_sleeve bearing_nut washer_housing"), KP, KA, 5)); print("FALSE: the sentence says about 0.8 mm")
def ankle_keeper_missing():
    a = S("adrive", "spring"); r = pick(a, "adrive", "screw enc_holder enc_magnet lock_nut tab_washer taper_sleeve hub back_iron magnet"); w = pick(a, "adrive", "keeper"); rest = pick(a, "adrive", "housing neck stator_resin lamination washer_shaft enc_chip enc_board end_cap")
    print("ankle's screw pushed back, keeper there:", slide({**r, **w}, rest, AP, -AA, 8, planes=6), "| no keeper:", slide(r, rest, AP, -AA, 8, planes=6)); print("  the hub against housing and neck alone, back:", slide(r, pick(a, "adrive", "housing neck"), AP, -AA, 8, planes=6), "| forward, away from the chip:", slide(r, pick(a, "adrive", "housing neck"), AP, AA, 8, planes=6)); print("FALSE: no lip stands in this way; the magnet strikes the chip after 1 mm")
def ankle_bearing_reversed():
    a = S("adrive", "spring"); r = pick(a, "adrive", "screw enc_holder enc_magnet lock_nut tab_washer taper_sleeve hub back_iron magnet keeper washer_shaft bearing_shim pull_inner"); print("ankle, balls carry nothing, screw back:", slide(r, pick(a, "adrive", "housing neck pull_outer bearing_sleeve bearing_nut enc_chip"), AP, -AA, 8, planes=6)); print("FALSE: not the hub on the lip but the washer on the bearing's outer ring, after a third of a millimetre")
def ankle_nut_ring_missing():
    a = S("adrive", "spring"); t = {"x/push_tube": a["spring/push_tube"]}; n = pick(a, "adrive", "ball_nut nut_wiper return_insert"); print("tube pushed back over the nut, ring there:", slide({**t, "x/nut_ring": a["spring/nut_ring"]}, n, AP, -AA, 15, planes=6), "| no ring:", slide(t, n, AP, -AA, 15, planes=6)); toes()
def toes(): print(f"the rod's eye is {46} mm behind the ankle's axis at the same height (v2/layout.py: axis x 0 z 92, eye x -46 z 92). A tube that goes back into the drive lifts the eye and with it the heel's side: the toes go DOWN by {np.degrees(1 / 46):.2f} degrees for each mm. FALSE: the sentence says they come up")
def ankle_key_missing():
    a = S("adrive", "spring", "ankle"); t = a.group("spring/push_tube", "adrive/key"); print("tube with its key turned in the neck, bites after:", spin(t, a["adrive/neck"], AP, AA, 10, 1), "degrees | tube without key in the neck:", spin(a["spring/push_tube"], a["adrive/neck"], AP, AA, 90, 15)); print("rod end and race turned about the drive, ball on its pin: bite into the ankle block's fork after", spin(a.group("spring/rod_end", "spring/race"), a["ankle/block"], AP, AA, 20, 2), "degrees; rod end, tube and nut are locked to each other"); print("FALSE: without the key the tube turns some 12 degrees, then the fork holds it and the foot moves")
def ankle_stop_ring_missing():
    a = S("adrive", "spring"); t = pick(a, "spring", "push_tube"); h = pick(a, "adrive", "housing neck washer_housing"); s, z = slide(t, {**h, **pick(a, "adrive", "stop_ring")}, AP, -AA, 25, planes=6), slide(t, h, AP, -AA, 25, planes=6); print("tube goes back (toes down), ring there:", s, "| no ring:", z)
    b = S("adrive"); print("  steel or rubber? the ring's piece list:", [q.get("material") or q.get("mat") for q in json.load(open(R + "/v2/out/adrive.json"))["parts"] if q["id"] == "stop_ring"], "toes down at the ring:", f"{np.degrees(16.2 / 46):.0f} degrees")
def hertz(Q, rb, rg, rs, nu=.3, Em=2.06e5):
    """largest pressure, MPa, of a ball (rb) pressed with Q newton into a groove (rg across it, rs along it: + = bulges towards the ball); Hertz with the Brewe-Hamrock fits"""
    ax, ay = 1 / rb + 1 / rs, 1 / rb - 1 / rg; Rx, Ry = 1 / ax, 1 / ay; R0 = 1 / (ax + ay); k = 1.0339 * (Ry / Rx) ** .636; e = 1.0003 + .5968 * Rx / Ry; E1 = Em / (1 - nu ** 2); a = (6 * k * k * e * Q * R0 / np.pi / E1) ** (1 / 3); return 1.5 * Q / (np.pi * a * a / k)
def ball_track(n):
    """push, N, at which the fullest ball of n reaches 4200 MPa (the pressure to which ball bearings are rated: a dent of a ten-thousandth of the ball)"""
    k = S("kdrive"); C = np.array([(np.array(b.bounding_box())[:3] + np.array(b.bounding_box())[3:]) / 2 for b in k["kdrive/ball"]]); D = float(np.ptp(np.array(k["kdrive/ball"][0].bounding_box()).reshape(2, 3), 0).max()); rm = float(np.mean([np.linalg.norm((c - KP) - KA * np.dot(c - KP, KA)) for c in C])); rb = D / 2; rg = .532 * D; rs = (rm - rb * np.cos(np.pi / 4)) / np.cos(np.pi / 4); f = lambda F: hertz(F / (n * np.sin(np.pi / 4)), rb, rg, rs); lo, hi = 100., 5e4
    while hi - lo > 1: m = (lo + hi) / 2; lo, hi = (m, hi) if f(m) < 4200 else (lo, m)
    return round(lo), len(C), round(D, 3), round(rm, 2)
def balls_three():
    a, b = ball_track(18), ball_track(16); print(f"{a[1]} balls of {a[2]} mm drawn, middle {a[3]} mm from the axis, groove .532 of the ball (order's 1.69 mm): 18 balls take {a[0]} N, 16 take {b[0]}, {100 - 100 * b[0] / a[0]:.0f} % less. Largest push in making/why/walk.mjs: 893 N on the level, 5,788 N when the brake slips"); print("balls_ten: 7 balls take", ball_track(7)[0], "N; stairs at 100 kg 2,252, the published mean stumble at 100 kg 4,252, largest push in the walker's own trips 2,376")
ALL = [f for n, f in list(globals().items()) if callable(f) and n in ("nut_missing", "taper_missing", "brake_key_missing", "cross_pin_missing", "stator_unglued", "springs_three", "ball_bearing_reversed", "ankle_keeper_missing", "ankle_bearing_reversed", "ankle_nut_ring_missing", "ankle_key_missing", "ankle_stop_ring_missing", "balls_three")]
if __name__ == "__main__":
    for f in ALL:
        if len(sys.argv) < 2 or f.__name__ in sys.argv[1:]: print("==", f.__name__, flush=True); f()
