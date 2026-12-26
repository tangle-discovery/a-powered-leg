"""Swing-phase trip, elevating strategy: the foot is caught just after toe-off and lifted over the obstacle.
Angles and moments are traced from one person's curves (King et al. 2019 Fig. 6 and 9). Ground force is ASSUMED in shape."""
import json, os, numpy as np
from model import gait, G, HERE
V = 1.1                                   # m/s, published treadmill speed
GROUP = dict(unperturbed_ankle=1.46, knee_ext=2.1, knee_ext_sd=.4, ankle_pf=1.53, ankle_pf_sd=.2, hip_ext=2.1, fz=19.6, fz_sd=2.5, braking=2.95)   # Fig. 10, N=7, read from bars +-0.05
CONTACT, OFF, TRIP = 112.5, 165., 74.     # % of a normal stride: recovery contact, toe-off, obstacle contact (Fig. 6)
def stumble_case():
    K = json.load(open(f'{HERE}/data/king2019_elevating.json')); x = np.array(K['pct_stride']); s = np.linspace(0, 200, 101)
    M = max(-np.array(K['ankle_Nm_unperturbed'], float)[~np.isnan(np.array(K['ankle_Nm_unperturbed'], float))]) / GROUP['unperturbed_ankle']
    g = lambda k: np.interp(s, x, np.array(K[k], float))
    lv = gait(100, V, 'level'); T = lv['stride_s']; t = s / 100 * T
    knee, ank, hip = g('knee_deg'), g('ankle_deg'), g('hip_deg'); mk, ma = -g('knee_Nm') / M, -g('ankle_Nm') / M
    wk, wa = np.gradient(np.radians(knee), t), np.gradient(np.radians(ank), t)
    fz = np.interp(s, lv['pct'], lv['grf_v_N_per_kg'], right=0); fx = np.interp(s, lv['pct'], lv['grf_ap_N_per_kg'], right=0)
    off0 = np.where(lv['grf_v_N_per_kg'] > .5)[0].max(); u = np.clip((s - CONTACT) / (OFF - CONTACT), 0, 1); inside = (s >= CONTACT) & (s <= OFF)
    sh, sa = (np.interp(u * off0, lv['pct'], lv[k]) for k in ('grf_v_N_per_kg', 'grf_ap_N_per_kg'))
    e = lambda y, target: 1 + (target / y - 1) * np.exp(-(np.maximum(u - .22, 0) / .22) ** 2)
    pkz = lv['grf_v_N_per_kg'][:32].max(); pkx = -lv['grf_ap_N_per_kg'].min()
    fz = np.where(inside, sh * e(pkz, GROUP['fz']), np.where(s <= off0, fz, 0)); fx = np.where(inside, np.where(sa < 0, sa * GROUP['braking'] / pkx, sa), np.where(s <= off0, fx, 0))
    fz = np.maximum(fz, 0); load = fz > 1; cop = np.where(load, np.clip((ma - fx * .095) / np.where(load, fz, 1), -.06, .19), np.nan)
    pk, pa = -mk * wk, -ma * wa; r = lambda a: [None if not np.isfinite(v) else round(float(v), 4) for v in a]
    c = dict(knee_deg=r(knee), ankle_deg=r(ank), hip_deg=r(hip), knee_Nm_per_kg=r(mk), ankle_Nm_per_kg=r(ma), hip_Nm_per_kg=r(-g('hip_Nm') / M),
             knee_W_per_kg=r(pk), ankle_W_per_kg=r(pa), knee_rad_per_s=r(wk), ankle_rad_per_s=r(wa), grf_v_N_per_kg=r(fz), grf_ap_N_per_kg=r(fx), cop_x_m=r(cop),
             stride_s=round(2 * T, 4), normal_stride_s=round(T, 4), pct_of_normal_stride=r(s), speed_mps=V, sd=None,
             events_pct_of_normal_stride=dict(trip=TRIP, recovery_contact=CONTACT, recovery_toe_off=OFF),
             group_peaks_recovery_stance=dict(knee_ext_Nm_per_kg=[2.1, .4], ankle_pf_Nm_per_kg=[1.53, .2], hip_ext_Nm_per_kg=[2.1, .65], grf_v_N_per_kg=[19.6, 2.5], grf_braking_N_per_kg=[2.95, .75], note='mean, SD of 7 people; read from bar chart, about +-0.05 (forces +-0.3)'),
             source=f'ONE EXAMPLE, NOT AN AVERAGE. Arrays span TWO normal strides (stride_s is the whole window). Angles and joint moments: traced from the published curves of a single able-bodied person, elevating strategy, King et al. 2019 J NeuroEng Rehabil 16:69 https://doi.org/10.1186/s12984-019-0527-7 (CC BY 4.0). Divided by an inferred body mass of {M:.0f} kg (assumed: their normal ankle peak equals the group mean). Time from this model at 1.1 m/s. Powers computed. Ground force: ASSUMED shape (this model\'s level curve stretched over the recovery step) scaled to the published group peak; cop_x_m follows from it. Design to group_peaks, which exceed this one person\'s knee peak.')
    P = lambda y: dict(max=round(float(np.nanmax(y)), 3), at_pct=float(s[np.nanargmax(y)]), min=round(float(np.nanmin(y)), 3), min_at_pct=float(s[np.nanargmin(y)]))
    W = lambda p: dict(positive_J_per_kg=round(float(np.trapezoid(np.maximum(p, 0), t)), 4), negative_J_per_kg=round(float(np.trapezoid(np.minimum(p, 0), t)), 4))
    return c, dict(stride_s=2 * T, n=1, inferred_mass_kg=M, knee_Nm_per_kg=P(mk), ankle_Nm_per_kg=P(ma), knee_W_per_kg=P(pk), ankle_W_per_kg=P(pa), knee_work=W(pk), ankle_work=W(pa), grf_v=P(fz), knee_speed=P(wk))
