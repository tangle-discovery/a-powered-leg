"""Joint-centre offset forward of the lateral markers, fitted to the moments published with the BUILD
data (Lencioni). The lateral malleolus and lateral condyle markers are not the joint centres."""
import numpy as np, json
from scipy.optimize import least_squares
from idyn import inverse_dynamics
Z = dict(np.load('data/lencioni_strides.npz')); q = np.linspace(0, 1, 101)
rng = np.random.default_rng(0); I = np.concatenate([rng.choice(np.where(Z['task'] == t)[0], 60, False) for t in range(3)])
def run(i, ea, ek):
    g = {k: Z[k][i].astype(float) for k in Z}
    d = (ek - ea) / (g['ls'] * g['H'])
    return g, inverse_dynamics(q * g['T'], g['ax'] + ea, g['az'], g['th_sh'] + d, g['th_ft'], np.radians(g['knee']),
        g['Fx'], g['Fz'], g['Mw'] - ea * g['Fz'], 1., g['H'], g['ls'], .245, g['lmt'])
def res(p):
    r = []
    for i in I:
        g, m = run(i, *p); r += [m['ankle'][3:98] - g['mank'][3:98], m['knee'][3:98] - g['mknee'][3:98]]
    return np.concatenate(r)
s = least_squares(res, [.015, 0.], diff_step=.01, x_scale=.01)
ea, ek = map(float, s.x)
X = []
for i in range(len(Z['v'])):
    g, m = run(i, ea, ek); X.append([[np.sqrt(np.mean((m[k][3:98] - g[p][3:98]) ** 2)), np.corrcoef(m[k][3:98], g[p][3:98])[0, 1], m[k].max(), g[p][3:98].max()]
                                    for k, p in (('ankle', 'mank'), ('knee', 'mknee'), ('hip', 'mhip'))])
X = np.array(X); out = dict(ankle_offset_m=round(ea, 4), knee_offset_m=round(ek, 4), check={})
for t, tn in enumerate(('level', 'up', 'down')):
    for j, k in enumerate(('ankle', 'knee', 'hip')):
        a = np.median(X[Z['task'] == t][:, j], 0); out['check'][f'{tn}_{k}'] = dict(zip(('rmse_Nm_per_kg', 'r', 'peak_mine', 'peak_published'), [round(float(x), 3) for x in a]))
json.dump(out, open('data/joint_centres.json', 'w'), indent=1); print(json.dumps(out, indent=0))
