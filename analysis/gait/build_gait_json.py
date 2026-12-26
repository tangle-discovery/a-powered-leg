"""model.py -> gait.json (reference user 100 kg, 1.80 m) and data/summary.json"""
import json, os, warnings, numpy as np
from model import gait, between_subject_sd, PROSTHESIS, q
CASES = {'level_0.8': ('level', .8), 'level_1.25': ('level', 1.25), 'level_1.6': ('level', 1.6), 'stair_up': ('stair_up', None), 'stair_down': ('stair_down', None)}
KEYS = ['knee_deg', 'ankle_deg', 'hip_deg', 'knee_Nm_per_kg', 'ankle_Nm_per_kg', 'hip_Nm_per_kg', 'knee_W_per_kg', 'ankle_W_per_kg',
        'knee_rad_per_s', 'ankle_rad_per_s', 'grf_v_N_per_kg', 'grf_ap_N_per_kg', 'cop_x_m', 'shank_lean_deg', 'foot_pitch_deg']
SRC = ('computed: analysis/gait/model.py, inverse dynamics on speed-regressed motion and ground force from published data, '
       'Lencioni et al. 2019 Sci Data 6:309 https://doi.org/10.1038/s41597-019-0323-z (29 adults, CC0). Able-bodied people. ')
SRC_ST = ('published moments, angles and ground force averaged over 14-15 people on 17.8 cm steps, Molinaro et al. 2024, data CC0 https://zenodo.org/records/10849318; '
          'able-bodied people wearing a powered hip exoskeleton. cop_x_m computed from the ankle moment. Run 0.28 m, pelvic tilt and ankle height assumed.')
r4 = lambda a: [None if not np.isfinite(x) else round(float(x), 4) for x in a]
def work(p, T):
    f = lambda y: float(np.trapezoid(y, q * T)); return dict(positive_J_per_kg=round(f(np.maximum(p, 0)), 4), negative_J_per_kg=round(f(np.minimum(p, 0)), 4))
def pk(y): i = int(np.nanargmax(y)); j = int(np.nanargmin(y)); return dict(max=round(float(y[i]), 3), at_pct=i, min=round(float(y[j]), 3), min_at_pct=j)
def case(name):
    a, v = CASES[name]; g = gait(100, v, a); s, n = between_subject_sd(a, v or 1.25); p = gait(100, v, a, prosthesis=PROSTHESIS)
    c = {k: r4(g[k]) for k in KEYS}
    c.update(stride_s=round(g['stride_s'], 4), speed_mps=round(float(g['speed_mps']), 3), sd={k: r4(x) for k, x in s.items()}, sd_n_subjects=n,
             prosthesis={k: r4(p[k]) for k in ('knee_Nm_per_kg', 'ankle_Nm_per_kg', 'knee_W_per_kg', 'ankle_W_per_kg')},
             source=SRC if v else SRC_ST)
    S = dict(stride_s=c['stride_s'], n=n)
    for nm, G_ in (('able_bodied_masses', g), ('prosthesis_masses', p)):
        S[nm] = {f'{j}_{u}': pk(G_[f'{j}_{u}']) for j in ('knee', 'ankle') for u in ('Nm_per_kg', 'W_per_kg')}
        S[nm].update({f'{j}_work_per_stride': work(G_[f'{j}_W_per_kg'], g['stride_s']) for j in ('knee', 'ankle')})
    S['speeds_rad_per_s'] = {j: pk(g[f'{j}_rad_per_s']) for j in ('knee', 'ankle')}; S['grf_v'] = pk(g['grf_v_N_per_kg']); S['cop_x_m'] = pk(g['cop_x_m'])
    return c, S
if __name__ == '__main__':
    out, summ = {}, {}
    for n in CASES: out[n], summ[n] = case(n)
    if os.path.exists('stumble.py'):
        from stumble import stumble_case; out['stumble'], summ['stumble'] = stumble_case()
    json.dump(dict(status='model', mass_kg=100, height_m=1.80, pct=list(range(101)),
        conventions='knee flexion +, dorsiflexion +, hip flexion +; internal moments, knee/hip extension +, plantarflexion +; power + = generated; grf_ap + = pushes the body forward; cop_x_m forward of the ankle centre, null when load < 1 N/kg; pct is percent of stride from foot contact; the main moment arrays use able-bodied segment masses, `prosthesis` repeats them with the assumed prosthetic masses',
        prosthesis_assumed=PROSTHESIS, cases=out), open('gait.json', 'w'), separators=(',', ':'))
    json.dump(summ, open('data/summary.json', 'w'), indent=1)
    for n, s in summ.items():
        b = s.get('prosthesis_masses', s); print(n, s['stride_s'], {k: ((v['max'], v['min']) if 'max' in v else tuple(v.values())) for k, v in b.items() if isinstance(v, dict)})
