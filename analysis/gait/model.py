"""Walking model for a powered knee + ankle.

    from model import gait
    r = gait(mass=100, speed=1.25, activity='level')          # dict of 101-point arrays
    r = gait(100, 1.25, 'level', prosthesis=PROSTHESIS)       # same motion, prosthetic segment masses

Stairs are different: see _stair().
Level walking: segment motion, ground force and its moment about the ankle are regressed on
dimensionless speed v/sqrt(g*height) at each percent of the stride (Lencioni 2019, 29 adults, CC0).
Joint moments are then computed by Newton-Euler inverse dynamics (idyn.py), not interpolated.
Signs: knee flexion +, dorsiflexion +; moments internal, knee extension +, plantarflexion +; power + = generated.
"""
import os, json, numpy as np
from idyn import inverse_dynamics, INTACT, G
HERE = os.path.dirname(os.path.abspath(__file__))
q = np.linspace(0, 1, 101)
# Joint centre forward of the lateral marker [m]. 'fit' = fitted to the build data's own published moments.
OFFSETS = {'fit': None, 'anatomical': (0.005, 0.0)}
DEFAULT_OFFSET = 'fit'
# ASSUMED until the CAD fixes them: kg, COM from the knee / shank length, gyration radius / shank length
PROSTHESIS = dict(m_foot=1.0, m_shank=3.2, c_shank=0.42, r_shank=0.26)
_D = _S = None
_PINV, _COEF = {}, {}
KIN = ('ax', 'az', 'th_sh', 'th_ft', 'knee', 'ank', 'hip', 'Fx', 'Fz', 'Mw')
SCALE_H = ('ax', 'az', 'Mw')


def _data():
    global _D
    if _D is None:
        Z = {k: v.astype(float) for k, v in np.load(f'{HERE}/data/lencioni_strides.npz').items()}
        for k in SCALE_H: Z[k] = Z[k] / Z['H'][:, None]
        Z['vs'] = Z['v'] / np.sqrt(G * Z['H'])
        w = np.zeros(len(Z['v']))
        for t in range(3):
            for s in np.unique(Z['sub']):
                i = (Z['task'] == t) & (Z['sub'] == s); w[i] = 1 / max(i.sum(), 1)
        Z['w'] = w; Z['fit'] = json.load(open(f'{HERE}/data/joint_centres.json')); _D = Z
    return _D


def _basis(vs, order=2):
    return np.stack([np.asarray(vs, float) ** k for k in range(order + 1)], -1)


def features(vs, activity):
    """Regressed stride features at dimensionless speed vs (scalar)."""
    Z = _data(); t = {'level': 0, 'stair_up': 1, 'stair_down': 2}[activity]; i = Z['task'] == t
    B = _basis(Z['vs'][i], 2 if t == 0 else 0); W = np.sqrt(Z['w'][i])[:, None]; b = _basis(vs, B.shape[1] - 1)
    P = _PINV.setdefault(activity, None)
    if P is None: P = _PINV[activity] = np.linalg.pinv(B * W) * W.T
    f = lambda y: b @ (P @ y)
    if activity not in _COEF: _COEF[activity] = {k: P @ Z[k][i] for k in KIN}
    F = {k: b @ c for k, c in _COEF[activity].items()}
    F['T'] = float(np.exp(f(np.log(Z['T'][i] / np.sqrt(Z['H'][i] / G))[:, None])[0]))    # T*sqrt(g/H)
    F['ls'] = float(np.average(Z['ls'][i], weights=Z['w'][i])); F['lmt'] = float(np.average(Z['lmt'][i], weights=Z['w'][i]))
    F['vmean'] = float(np.average(Z['vs'][i], weights=Z['w'][i]))
    if t == 0:                                           # close the cycle
        for k in ('az', 'th_sh', 'th_ft', 'knee', 'ank', 'hip'):
            F[k] = F[k] - (F[k][-1] - F[k][0]) * (q - .5)
    return F


def dynamics(F, T, H, offset=None, M=1., prosthesis=None):
    o = OFFSETS[offset or DEFAULT_OFFSET]
    if o is None: j = _data()['fit']; o = (j['ankle_offset_m'], j['knee_offset_m'])
    ea, ek = o; t = q * T; ls = F['ls'] * H
    Mw = F['Mw'] * H - ea * F['Fz']
    m = inverse_dynamics(t, F['ax'] * H + ea, F['az'] * H, F['th_sh'] + (ek - ea) / ls, F['th_ft'], np.radians(F['knee']),
                         F['Fx'], F['Fz'], Mw, M, H, F['ls'], .245, F['lmt'], abs_seg=prosthesis)
    d = lambda y: np.gradient(np.radians(y), t, edge_order=2)
    m['w_knee'], m['w_ankle'], m['w_hip'] = d(F['knee']), d(F['ank']), d(F['hip'])
    m['p_knee'], m['p_ankle'], m['p_hip'] = -m['knee'] * m['w_knee'], -m['ankle'] * m['w_ankle'], -m['hip'] * m['w_hip']
    load = F['Fz'] > .1 * G
    m['cop'] = np.where(load, (Mw - F['Fx'] * F['az'] * H) / np.where(load, F['Fz'], 1), np.nan)
    return m


def _stairs():
    global _S
    if _S is None: _S = {k: v for k, v in np.load(f'{HERE}/data/molinaro_stairs.npz').items()}
    return _S


RISE, RUN, PELVIS_TILT, ANKLE_Z = 0.178, 0.28, 10., 0.095   # published step height; the other three are assumed


def _stair(activity, speed, height, mass, prosthesis):
    """Steady stair stride: mean of 14-15 people (Molinaro 2024) on 17.8 cm steps. Moments are the published
    ones; inverse dynamics is used only to add what a different shank and foot mass changes, and to turn the
    ankle moment back into a centre of pressure."""
    S = _stairs(); i = S['task'] == activity; f = {k: np.nanmean(S[k][i], 0).astype(float) for k in ('knee', 'ankle', 'hip', 'mknee', 'mankle', 'mhip', 'Fz', 'Fx')}
    v0 = 2 * RUN / float(np.mean(S['T'][i])); T = float(np.mean(S['T'][i])) * (v0 / speed if speed else 1); t = q * T
    for k in ('knee', 'ankle', 'hip'): f[k] = f[k] - (f[k][-1] - f[k][0]) * (q - .5)
    H = height; ls, lt = .246 * H, .245 * H; kn = np.radians(f['knee']); th = kn - np.radians(f['hip'] - PELVIS_TILT)
    up = 1 if activity == 'stair_up' else -1                 # hip moves on a straight line parallel to the stair
    ax = 2 * RUN * q - lt * np.sin(th - kn) - ls * np.sin(th); az = up * 2 * RISE * q - lt * np.cos(th - kn) - ls * np.cos(th)
    ft = th + np.radians(f['ankle']) - 0.35                # sole ~20 deg below the ankle-to-metatarsal line
    run = lambda Mw, p: inverse_dynamics(t, ax, az, th, ft, kn, f['Fx'], f['Fz'], Mw, mass, H, abs_seg=p)
    load = f['Fz'] > .1 * G
    m0 = run(np.zeros(101), None); Mw = np.where(load, f['mankle'] - m0['ankle'], 0); m = run(Mw, None)
    d = {k: 0. for k in ('ankle', 'knee', 'hip')}
    if prosthesis: mp = run(Mw, prosthesis); d = {k: mp[k] - m[k] for k in d}
    w = {k: np.gradient(np.radians(f[k]), t, edge_order=2) for k in ('knee', 'ankle', 'hip')}
    M = {k: f['m' + k] + d[k] for k in w}
    cop = np.where(load, (Mw - f['Fx'] * ANKLE_Z) / np.where(load, f['Fz'], 1), np.nan)
    return dict(pct=q * 100, knee_deg=f['knee'], ankle_deg=f['ankle'], hip_deg=f['hip'], knee_rad_per_s=w['knee'], ankle_rad_per_s=w['ankle'],
                knee_Nm_per_kg=M['knee'], ankle_Nm_per_kg=M['ankle'], hip_Nm_per_kg=M['hip'],
                knee_W_per_kg=-M['knee'] * w['knee'], ankle_W_per_kg=-M['ankle'] * w['ankle'], hip_W_per_kg=-M['hip'] * w['hip'],
                grf_v_N_per_kg=f['Fz'], grf_ap_N_per_kg=f['Fx'], cop_x_m=cop, shank_lean_deg=np.degrees(th), foot_pitch_deg=np.degrees(ft + .35),
                stride_s=T, mass_kg=mass, height_m=height, speed_mps=speed or v0)


def gait(mass=100., speed=1.25, activity='level', height=1.80, prosthesis=None, offset=None):
    """activity: 'level', 'stair_up', 'stair_down'. On stairs `speed` is the horizontal speed and only
    rescales cadence (None = as measured). Level speeds outside 0.6-2.0 m/s are extrapolation."""
    if activity != 'level': return _stair(activity, speed, height, mass, prosthesis)
    vs = speed / np.sqrt(G * height)
    F = features(vs, activity); T = F['T'] * np.sqrt(height / G)
    m = dynamics(F, T, height, offset, mass, prosthesis)
    return dict(pct=q * 100, knee_deg=F['knee'], ankle_deg=F['ank'], hip_deg=F['hip'],
                knee_rad_per_s=m['w_knee'], ankle_rad_per_s=m['w_ankle'],
                knee_Nm_per_kg=m['knee'], ankle_Nm_per_kg=m['ankle'], hip_Nm_per_kg=m['hip'],
                knee_W_per_kg=m['p_knee'], ankle_W_per_kg=m['p_ankle'], hip_W_per_kg=m['p_hip'],
                grf_v_N_per_kg=F['Fz'], grf_ap_N_per_kg=F['Fx'], cop_x_m=m['cop'],
                shank_lean_deg=np.degrees(F['th_sh']), foot_pitch_deg=np.degrees(F['th_ft'] - F['th_ft'][q.searchsorted(.25)]),
                stride_s=T, mass_kg=mass, height_m=height, speed_mps=speed)


def between_subject_sd(activity, speed=1.25, height=1.80, offset=None, window=.25):
    """SD between subject means after removing the modelled speed trend."""
    if activity != 'level':
        S = _stairs(); i = S['task'] == activity
        m = dict(knee_deg='knee', ankle_deg='ankle', hip_deg='hip', knee_Nm_per_kg='mknee', ankle_Nm_per_kg='mankle', hip_Nm_per_kg='mhip',
                 knee_W_per_kg='pknee', ankle_W_per_kg='pankle', grf_v_N_per_kg='Fz', grf_ap_N_per_kg='Fx')
        return {k: np.nanstd(S[v][i], 0, ddof=1) for k, v in m.items()}, int(i.sum())
    Z = _data(); t = {'level': 0, 'stair_up': 1, 'stair_down': 2}[activity]
    i = np.where((Z['task'] == t) & ((abs(Z['v'] - speed) < window) if t == 0 else True))[0]
    keys = dict(knee_deg='knee', ankle_deg='ank', hip_deg='hip', grf_v_N_per_kg='Fz', grf_ap_N_per_kg='Fx')
    out = {}
    for n in i:
        P = features(Z['vs'][n], activity); H = Z['H'][n]
        S = {k: Z[k][n] for k in KIN}; S.update(ls=Z['ls'][n], lmt=Z['lmt'][n])
        a, b = dynamics(S, Z['T'][n], H, offset), dynamics(P, P['T'] * np.sqrt(H / G), H, offset)
        r = {k: S[v] - P[v] for k, v in keys.items()}
        r.update(knee_Nm_per_kg=a['knee'] - b['knee'], ankle_Nm_per_kg=a['ankle'] - b['ankle'], hip_Nm_per_kg=a['hip'] - b['hip'],
                 knee_W_per_kg=a['p_knee'] - b['p_knee'], ankle_W_per_kg=a['p_ankle'] - b['p_ankle'], cop_x_m=a['cop'] - b['cop'])
        out.setdefault(int(Z['sub'][n]), []).append(r)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        S = {k: np.nanstd([np.nanmean([r[k] for r in v], 0) for v in out.values()], 0, ddof=1) for k in next(iter(out.values()))[0]}
    return S, len(out)


if __name__ == '__main__':
    for a, v in (('level', .8), ('level', 1.25), ('level', 1.6), ('stair_up', None), ('stair_down', None)):
        for o in OFFSETS:
            r = gait(100, v, a, offset=o)
            print(a, v, o, 'T %.2f' % r['stride_s'], *('%s %.2f/%.2f' % (k, np.nanmax(r[k]), np.nanmin(r[k])) for k in ('knee_Nm_per_kg', 'ankle_Nm_per_kg', 'knee_W_per_kg', 'ankle_W_per_kg', 'cop_x_m', 'grf_v_N_per_kg')))
