"""Hand checks for the two validation targets in targets.md. python3 validation/structure/hand_check.py   Units mm, N, MPa."""
import math
# --- Target 1: printed sandwich beam, three-point bending (PMC9865767)
b, h, t = 40.0, 13.6, 1.6            # width, depth, 4 rings x 0.4 mm
Ef, Ecap = 2400.0, 1700.0            # Onyx along / across the filament (cap layers are +-45 deg, so in between)
CORE = {"T45": (400.0, 109.0), "R20": (23.0, 45.0)}
MEAS = {"T45": {80: (864, 91), 120: (304, 33), 160: (136, 16)}, "R20": {80: (734, 102), 120: (263, 41), 160: (116, 19)}}
c, cap = h - 2 * t, 0.8              # core depth; two solid caps of 2 x 0.2 mm, 0.8 mm in total width
for k, (Ec, Gc) in CORE.items():
    bc = b - cap
    EI = Ef * b * (h**3 - c**3) / 12 + (Ec * bc + Ecap * cap) * c**3 / 12
    GA = (Gc * bc + 650.0 * cap) * (h - t)**2 / c     # thin-face sandwich shear stiffness
    for L, (m, sd) in MEAS[k].items():
        K = 1 / (L**3 / (48 * EI) + L / (4 * GA))
        print(f"T1 {k} span {L}: hand {K:.0f} N/mm, measured {m} +- {sd}, error {100*(K/m-1):+.0f}%")
# --- Target 2: 30 mm aluminium pylon bent at P5 condition II (PMC10443464)
F = 4434.75                          # mean of the four pylon-only failures
L = math.sqrt(74**2 + 21**2 + 650**2)
for wall in (1.71, 2.03):
    D, d = 30.0, 30.0 - 2 * wall
    Zp, A = (D**3 - d**3) / 6, math.pi * (D * D - d * d) / 4
    for u in (60, 100, 130):
        M = F * 650 / L * math.hypot(129 - 74 * u / 650, 19 + 21 * u / 650); N = F * 650 / L
        lo, hi = 100.0, 900.0        # full plastic section: M/(Zp s) = cos(pi/2 * N/(A s))
        for _ in range(60):
            s = (lo + hi) / 2
            lo, hi = (lo, s) if M / (Zp * s) < math.cos(math.pi / 2 * min(1, N / (A * s))) else (s, hi)
        print(f"T2 wall {wall} mm, section at u={u}: M {M/1e3:.0f} N.m, flow stress needed {s:.0f} MPa")
