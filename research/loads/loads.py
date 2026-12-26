"""ISO 10328 P5 load lines -> forces and moments at knee, mid-shank and ankle. Writes loads.json.
Run: python3 research/loads/loads.py            Units: mm, N, N.m
Axes (ISO): u up from bottom plane, f forward, o outward (lateral). CAD: x=f, z=u, y=+o left leg / y=-o right leg.
The force acts along the straight line joining the top (T) and bottom (B) load points. It compresses the leg."""
import json, math, pathlib
H = 650.0
PL = {"knee": 500.0, "mid_shank": 290.0, "ankle": 80.0}
LINE = {"I":  {"T": (82, -79), "B": (-48, 45)},
        "II": {"T": (55, -40), "B": (129, -19)},
        "II_2026draft": {"T": (55, -40), "B": (129, 19)}}
F = {"I":  dict(settling=1024, proof=2240, ultimate_ductile=3360, ultimate_brittle=4480, cyclic_min=50, cyclic_range=1330, cyclic_max=1380, final_static=2240),
     "II": dict(settling=920, proof=2013, ultimate_ductile=3019, ultimate_brittle=4025, cyclic_min=50, cyclic_range=1200, cyclic_max=1250, final_static=2013)}
F["II_2026draft"] = F["II"]
def at(cond, u, force):
    (fT, oT), (fB, oB) = LINE[cond]["T"], LINE[cond]["B"]
    f, o = fB + (fT - fB) * u / H, oB + (oT - oB) * u / H
    L = math.sqrt((fT - fB) ** 2 + (oT - oB) ** 2 + H ** 2)
    Ff, Fo, Fu = [-force * c / L for c in (fT - fB, oT - oB, H)]   # on the part below the cut
    r = dict(f_mm=f, o_mm=o, axial_N=-Fu, shear_f_N=Ff, shear_o_N=Fo,
             M_sagittal_Nm=-Fu * f / 1e3, M_frontal_Nm=-Fu * o / 1e3, twist_Nm=(f * Fo - o * Ff) / 1e3)
    r["M_bend_Nm"] = math.hypot(r["M_sagittal_Nm"], r["M_frontal_Nm"])
    return {k: round(v, 1) for k, v in r.items()}
out = {"units": "mm, N, N.m", "level": "P5 (body mass up to 100 kg)", "plane_height_mm": dict(top=H, bottom=0.0, **PL),
       "load_points_f_o_mm": LINE, "forces_N": F,
       "cycles": {"principal_test": 3e6, "ankle_foot_test": 2e6},
       "sections": {c: {p: {n: at(c, u, v) for n, v in F[c].items()} for p, u in PL.items()} for c in LINE},
       "torsion_test_Nm": 50, "foot_test": {"heel_platform_deg": -15, "toe_platform_deg": 20, "toe_out_deg": 7, "tilt_range_deg": [-20, 40],
        "stance_ms": 600, "static_proof_N": 2240, "static_ultimate_N": 4480, "cyclic_min_N": 50, "cyclic_max_N_each_end": 1330, "cycles": 2e6},
       "not_found": ["knee-lock test forces", "maximum-flexion test force", "torsion twist limit", "ISO 22675 cyclic peak and valley forces and their exact instants"],
       "status": "see loads.md: each value tagged with source and confidence"}
# Check against ISO 10328:2006/FDAmd 1 Table B.3, cyclic force, N.m
chk = [("I ankle sagittal", at("I", 80, 1330)["M_sagittal_Nm"], -41.0), ("II ankle sagittal", at("II", 80, 1200)["M_sagittal_Nm"], 143.0),
       ("I knee frontal", abs(at("I", 500, 1330)["M_frontal_Nm"]), 64.1), ("II knee frontal", abs(at("II", 500, 1200)["M_frontal_Nm"]), 41.7)]
out["check_vs_Table_B3"] = [dict(what=w, computed=c, printed=p, diff_pct=round(100 * (c - p) / p, 1)) for w, c, p in chk]
pathlib.Path(__file__).with_name("loads.json").write_text(json.dumps(out, indent=1))
for c in out["check_vs_Table_B3"]: print(c); assert abs(c["diff_pct"]) < 2
for c in LINE:
    for p in PL:
        for n in ("proof", "ultimate_ductile", "ultimate_brittle", "cyclic_max"): print(c, p, n, out["sections"][c][p][n])
