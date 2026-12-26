"""python making/why/phases.py [name ..]      what a wrong wire or a turned angle magnet does to the motor's torque: a three-phase motor with 10 pole pairs reckoned from its windings, each time right and with the one mistake in it.
Nobody who wrote the sentences made this; it takes no number from analysis/leg2/drivejoints.py. Not built, not measured.
The motor: three windings, voltage by turning a sine (the maker gives one constant, no shape: assumed), resistance and inductance of the maker's sheet as kept in analysis/leg2/drivejoints.py's note (.0965 ohm, .1065 mH a phase), 10 pole pairs (20 magnets: v2/out/kdrive.json).
The board: it measures the three currents in its own leads, turns them by the angle its chip gives, and drives voltages until the measured current stands across the field as ordered (what every such board does; gains assumed). It knows nothing of the mistake.
The shaft is turned slowly by hand through two electrical turns; printed is the torque as a share of what the right motor gives for the same order."""
import sys, json, os
import numpy as np
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
P = 10; RES, IND, KE = .0965, .1065e-3, .0347 / np.sqrt(3); I = 20.; VMAX = 21.
A = np.array([0., -2 * np.pi / 3, 2 * np.pi / 3])
def bench(offset=0., swap=False, flip=False, open_=False, fixed=False, delta=False, w=4., turns=2):
    """offset: degrees the angle magnet sits wrong, of the shaft. w: turning speed of the shaft, rad/s. Returns shaft angles and torque/right torque, and the largest measured current/ordered"""
    dt = 1e-5; T = turns * 2 * np.pi / P / w; n = int(T / dt); i = np.zeros(3); s = np.zeros(2); th = 0.; out = []; cur = []; kp, ki = .25, 230.; pas = np.array([[1., -.5, -.5], [0, np.sqrt(3) / 2, -np.sqrt(3) / 2]]) * 2 / 3; back = np.array([[1, 0], [-.5, np.sqrt(3) / 2], [-.5, -np.sqrt(3) / 2]])
    m = np.array([1., 1., -1. if flip else 1.])                             # flip: the third winding is joined by its wrong end
    q = [0, 2, 1] if swap else [0, 1, 2]                                    # which of the board's leads feeds which winding
    # delta: seen from the leads a ring of three is a star with a third of the resistance and inductance, whose phases carry 1/sqrt 3 of the lead's current; its torque for a lead ampere is reckoned from the ring's own currents below
    for k in range(n):
        th += w * dt; e = P * th; f = -np.sin(e + A)                        # flux by turning, one for each winding; torque of winding j = KE * P-scaled * f_j * i_j
        emf = KE * w * f * m; g = 0. if fixed else e + np.radians(offset) * P; c, d = np.cos(g), np.sin(g); lead = np.zeros(3); lead[:] = i[np.argsort(q)] if swap else i
        ab = pas @ lead; dq = np.array([c * ab[0] + d * ab[1], -d * ab[0] + c * ab[1]]); err = np.array([0., I]) - dq; s = np.clip(s + ki * err * dt, -VMAX, VMAX); u = np.clip(kp * err + s, -VMAX, VMAX)
        v = back @ np.array([c * u[0] - d * u[1], d * u[0] + c * u[1]]); vw = np.empty(3)
        for lead_, win in enumerate(q): vw[win] = v[lead_]
        if open_: net = (vw[0] - emf[0]) - (vw[1] - emf[1]) - 2 * RES * i[0]; di = net / 2 / IND * dt; i = i + np.array([di, -di, 0.])
        else: x = vw - emf - RES * i; x -= x.mean(); i = i + x / IND * dt
        if k > n // turns: out.append((th, float((f * m * i).sum()) / (1.5 * I))); cur.append(np.abs(i).max() / I)
    a = np.array(out); return a[:, 0], a[:, 1], float(max(cur))
def said(name, **k):
    th, t, c = bench(**k); x = np.sign(t); zeros = int((np.abs(np.diff(x[x != 0])) > 0).sum()); low = int(((t[1:-1] < t[:-2]) & (t[1:-1] <= t[2:]) & (t[1:-1] < t.min() + .05 * max(np.ptp(t), 1e-3))).sum()) if np.ptp(t) > .02 else 0
    r = dict(mean=round(float(t.mean()), 3), least=round(float(t.min()), 3), most=round(float(t.max()), 3), lows_in_a_turn=low * P, changes_of_sign_in_a_turn=zeros * P, current=round(c, 2)); print(f"{name:34}", r); return r
def ring():
    """star and ring (delta) from the same three windings: lead amperes for the same torque, and heat in copper"""
    e = np.linspace(0, 2 * np.pi, 720, endpoint=False)[:, None]; f = -np.sin(e + A); i = f                     # windings carry a sine in step with their voltage, in both cases: same torque, same copper loss
    star = np.abs(i).max(); lead = i - np.roll(i, 1, axis=1); r = np.abs(lead).max() / star; print(f"star -> ring: same winding currents, same copper heat; the lead carries {r:.3f} times the current, so an ampere in the lead gives {100 / r:.0f} % of the torque; heat in the board's switches grows {r * r:.2f} times"); return r
def flipped():
    """one of the 20 magnets the wrong way round, or left out: torque lost, and how often in a turn the motor feels it. Each tooth of the 18 (v2/out) sees the flux of the magnets before it; the pull on the iron goes with its square"""
    N, S = 20, 18; th = np.linspace(0, 2 * np.pi, 7200, endpoint=False); tooth = 2 * np.pi / S; o = {}
    def flux(sig, at):                                                      # flux into a tooth .75 of a pitch wide, magnets filling .9 of theirs, edges soft over 2 degrees
        x = np.linspace(-.375, .375, 61) * tooth; phi = at[:, None] + x; k = phi / (2 * np.pi / N); j = np.floor(k).astype(int) % N; y = k - np.floor(k); soft = np.clip(np.minimum(y - .05, .95 - y) / .11, 0, 1); return (np.array(sig)[j] * soft).mean(1)
    for name, sig in (("right", [(-1) ** k for k in range(N)]), ("one turned", [(-1) ** k if k else -1 for k in range(N)]), ("one missing", [(-1) ** k if k else 0 for k in range(N)])):
        F = np.stack([flux(sig, tooth * s - th) for s in range(S)]); W = (F ** 2).sum(0); cog = np.gradient(W, th); spec = np.abs(np.fft.rfft(cog)) / len(th); top = int(np.argmax(spec[1:]) + 1)
        c = np.array([0, 0, 0, 1, 1, 1, 2, 2, 2] * 2); sg = np.array([1, -1, 1] * 6)                     # 18 teeth, 20 poles: coils of a phase stand three side by side, wound to and fro
        lam = np.stack([(F[c == p] * sg[c == p][:, None]).sum(0) for p in range(3)]); E = np.gradient(lam, th, axis=1); o[name] = (E, cog, top)
    E0 = o["right"][0]; T0 = (E0 * E0).sum(0)
    for n in ("one turned", "one missing"): E, cog, top = o[n]; s = np.abs(np.fft.rfft(cog)) / len(th); print(f"{n}, of 20 magnets: mean torque {(E * E0).sum(0).mean() / T0.mean():.3f} of the right motor's; pull on the iron, largest: {np.abs(cog).max() / max(np.abs(o['right'][1]).max(), 1e-9):.0f} times the right motor's, and it comes {top} times in a turn (what comes once a turn: {s[1] / s[1:].max():.4f} of that)")
CASES = {"right": {}, "magnet_3deg": dict(offset=3), "magnet_9deg": dict(offset=9), "magnet_18deg": dict(offset=18), "knee_angle_magnet_loose 4.5": dict(offset=4.5), "knee_angle_magnet_loose 12": dict(offset=12), "phases_swapped": dict(swap=True), "star_end_swapped": dict(flip=True), "star_end_open": dict(open_=True), "knee_angle_data_swapped": dict(fixed=True)}
if __name__ == "__main__":
    want = sys.argv[1:]
    for n, k in CASES.items():
        if not want or n.split()[0] in want or n == "right": said(n, **k)
    if not want or "wound_delta" in want: ring()
    if not want or "rotor_magnet_flipped" in want: flipped()
    if not want or "star_end_swapped" in want:
        E = np.exp(1j * A); v = lambda e: [round(abs(e[a] - e[b]), 2) for a, b in ((0, 1), (1, 2), (2, 0))]; F = E.copy(); F[2] *= -1; print("voltage between two leads when the shaft is turned by hand, in phases: right", v(E), " one end swapped", v(F))
