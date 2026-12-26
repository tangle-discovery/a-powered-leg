"""Model against data it never saw. Writes results.json and the plots. python validate.py [--offset anatomical]"""
import sys, os, json, warnings, numpy as np, scipy.io as sio
HERE = os.path.dirname(os.path.abspath(__file__)); GD = os.path.join(HERE, '../../analysis/gait'); sys.path.insert(0, GD)
from model import gait, q
off = sys.argv[sys.argv.index('--offset') + 1] if '--offset' in sys.argv else 'fit'
warnings.simplefilter('ignore')
V = ['knee_deg', 'ankle_deg', 'knee_Nm_per_kg', 'ankle_Nm_per_kg', 'knee_W_per_kg', 'ankle_W_per_kg', 'grf_v_N_per_kg', 'grf_ap_N_per_kg', 'cop_travel_m']
def load():
    D = []
    R = np.load(f'{HERE}/data/reznick.npz'); m = dict(knee_deg='knee', ankle_deg='ankle', knee_Nm_per_kg='mknee', ankle_Nm_per_kg='mankle', knee_W_per_kg='pknee', ankle_W_per_kg='pankle', grf_v_N_per_kg='Fz', grf_ap_N_per_kg='Fx', cop_travel_m='cop')
    for v in (.8, 1., 1.2):
        i = (R['task'] == 'level') & (R['v'] == v); D.append(('Reznick 2021', f'level {v}', 'level', v, R['H'][i].mean(), {k: R[c][i] for k, c in m.items()}, R['T'][i].mean()))
    for t in ('stair_up', 'stair_down'):
        i = (R['task'] == t) & (R['stair'] == 30); D.append(('Reznick 2021', f'{t} 30 deg', t, None, R['H'][i].mean(), {k: R[m[k]][i] for k in ('knee_deg', 'ankle_deg')}, np.nan))
    O = np.load(f'{HERE}/data/molinaro.npz')
    for c, v in (('level_0.8', .8), ('level_1.25', 1.25), ('level_1.6', 1.6)):
        i = O['task'] == c; D.append(('Molinaro 2024', c.replace('_', ' '), 'level', v, 1.75, {k: O[x][i] for k, x in m.items() if k != 'cop_travel_m'}, np.nanmean(O['T'][i])))
    # Lencioni's own published stair moments (a two-step staircase, so only stance is comparable with steady stairs)
    Z = np.load(f'{GD}/data/lencioni_strides.npz'); Zt, Zs = Z['task'], Z['sub']; Zd = dict(knee_Nm_per_kg=Z['mknee'], ankle_Nm_per_kg=Z['mank'], grf_v_N_per_kg=Z['Fz'])
    for t, a in ((1, 'stair_up'), (2, 'stair_down')):
        S = np.unique(Zs[Zt == t]); D.append(('Lencioni 2019', f'{a} stance', a, None, 1.72, {k: np.array([y[(Zt == t) & (Zs == n)].mean(0) for n in S]) for k, y in Zd.items()}, np.nan))
    L = sio.loadmat(f'{GD}/data/nuckols2020_summary_CC0.mat', squeeze_me=True, struct_as_record=False)['Summary'].walk.level
    a = -L.ANK.Ang.In
    D.append(('Nuckols 2020', 'level 1.25', 'level', 1.25, 1.75, dict(knee_deg=L.KNEE.Ang.In, ankle_deg=a - a.mean(1, keepdims=True), knee_Nm_per_kg=L.KNEE.Mom.In, ankle_Nm_per_kg=L.ANK.Mom.In, knee_W_per_kg=L.KNEE.Pow.In, ankle_W_per_kg=L.ANK.Pow.In), 1.099))
    return D
def compare():
    out = []; curves = {}
    for src, lab, act, v, H, Y, T in load():
        g = gait(75, v, act, height=H, offset=off); g['cop_travel_m'] = g['cop_x_m'] - np.nanmean(g['cop_x_m'][15:51])
        for k in Y:
            y = np.asarray(Y[k], float); y = y[~np.isnan(y).all(1)]
            if len(y) < 3: continue
            mu, sd = np.nanmean(y, 0), np.nanstd(y, 0, ddof=1); x = g[k]
            if src.startswith('Nuck') and k == 'ankle_deg': x = x - x.mean()
            ok = np.isfinite(mu) & np.isfinite(x) & np.isfinite(sd)
            if 'stance' in lab:                                   # stretch both to stance = 0-60 %
                gs = np.where(g['grf_v_N_per_kg'] > .5)[0].max(); ys = np.where(np.nanmean(Y['grf_v_N_per_kg'], 0) > .5)[0].max()
                x = np.interp(q * gs / .6, q * 100, x); mu, sd = (np.interp(q * ys / .6, q * 100, z) for z in (mu, sd)); y = np.array([np.interp(q * ys / .6, q * 100, r) for r in y]); ok = q <= .6
            if k == 'cop_travel_m': ok &= (q > .03) & (q < .58) & (np.isfinite(y).sum(0) > 3)
            e = x - mu; i = np.nanargmax(np.where(ok, abs(mu), np.nan)); s = np.sign(mu[i])
            pm, pd_ = np.nanmax(s * x[ok]), s * mu[i]
            # what an average member of the held-out group scores against the group's mean
            typ = float(np.median([np.sqrt(np.nanmean((r[ok] - mu[ok]) ** 2)) for r in y]))
            sh = min((float(np.sqrt(np.mean((np.interp(q[ok] - d, q, x) - mu[ok]) ** 2))), d) for d in np.arange(-.04, .0401, .005)) if ok.all() else (float('nan'), float('nan'))
            bias = float(np.mean(e[ok]))
            out.append(dict(data=src, case=lab, quantity=k, n=len(y), mean_offset=bias, rmse_offset_removed=float(np.std(e[ok])), rmse_after_time_shift=sh[0], best_shift_pct=float(100 * sh[1]), rmse=float(np.sqrt(np.mean(e[ok] ** 2))), typical_person_rmse=typ, max_abs_error=float(np.max(abs(e[ok]))), max_error_at_pct=int(np.where(ok)[0][np.argmax(abs(e[ok]))]),
                peak_model=float(s * pm), peak_data=float(mu[i]), peak_error_pct=float(100 * (pm / pd_ - 1)), inside_1sd_pct=float(100 * np.mean(abs(e[ok]) <= sd[ok])), inside_2sd_pct=float(100 * np.mean(abs(e[ok]) <= 2 * sd[ok]))))
            curves[(src, lab, k)] = (x, mu, sd, ok)
        if v: out.append(dict(data=src, case=lab, quantity='stride_s', n=0, peak_model=g['stride_s'], peak_data=float(T), peak_error_pct=float(100 * (g['stride_s'] / T - 1))))
    return out, curves
if __name__ == '__main__':
    R, C = compare(); json.dump(R, open(f'{HERE}/results_{off}.json', 'w'), indent=0)
    print(f"{'data':14s}{'case':20s}{'quantity':18s}  rmse  (typ) [shifted,by%] offs-free peak model/data  err%  in1SD in2SD")
    for r in R: print(f"{r['data']:14s}{r['case']:20s}{r['quantity']:18s}" + (f"{r['rmse']:6.3f} ({r['typical_person_rmse']:.3f}) [{r['rmse_after_time_shift']:.3f},{r['best_shift_pct']:.1f}] {r['rmse_offset_removed']:.3f} {r['peak_model']:7.2f}/{r['peak_data']:.2f} {r['peak_error_pct']:6.1f} {r['inside_1sd_pct']:5.0f} {r['inside_2sd_pct']:5.0f}" if 'rmse' in r else f"  {r['peak_model']:.2f}/{r['peak_data']:.2f} {r['peak_error_pct']:.1f}"))
    if off == 'fit':
        from plots import draw; draw(C)
