"""Molinaro (Zenodo 10849318, CC0) csv zips -> subject-mean strides, level 0.8/1.25/1.6 m/s and 17.8 cm stairs.
Subjects wore a powered hip exoskeleton. usage: python extract_molinaro.py <folder of ABxx.zip>"""
import sys, glob, os, zipfile, io, numpy as np, pandas as pd
q = np.linspace(0, 1, 101); R = []
for z in sorted(glob.glob(sys.argv[1] + '/AB*.zip')):
    Z = zipfile.ZipFile(z); names = Z.namelist(); sub = os.path.basename(z)[:-4]
    trials = sorted({n.rsplit('/', 1)[0] for n in names if n.endswith('moment.csv')})
    rd = lambda t, f: pd.read_csv(io.BytesIO(Z.read(f'{t}/{f}.csv')))
    mass = None; S = {}
    want = {'level_0.8': 'LG_C0p0_S0p8_', 'level_1.25': 'LG_C0p0_S1p25_', 'level_1.6': 'LG_C0p0_S1p6_', 'stair_up': 'SA_C17p8', 'stair_down': 'SD_Cn17p8'}
    for case, key in want.items():
        for t in [t for t in trials if t.split('/')[-1].startswith(key)]:
            A, Mo, G, P = (rd(t, f) for f in ('angle', 'moment', 'grf', 'gp')); tm = A['time'].values
            if case.startswith('level'):
                tot = (G['fp_vy_l'] + G['fp_vy_r']).values; g = np.isfinite(tot); w = np.nanmean(tot[g]) / 9.81
                if case == 'level_1.25' or mass is None: mass = w
            for s in 'lr':
                ph = P[f'gp_hs_{s}'].values; st = np.where((ph[:-1] > .9) & (ph[1:] < .1))[0] + 1
                for a, b in zip(st[:-1], st[1:]):
                    sl = slice(a, b); T = tm[b] - tm[a]
                    if not .6 < T < 2.2: continue
                    c = dict(knee=-np.degrees(A[f'knee_angle_{s}'].values[sl]), ankle=-np.degrees(A[f'ankle_angle_{s}'].values[sl]), hip=-np.degrees(A[f'hip_angle_{s}'].values[sl]),
                             mknee=Mo[f'knee_moment_{s}'].values[sl], mankle=Mo[f'ankle_moment_{s}'].values[sl], mhip=Mo[f'hip_moment_{s}'].values[sl],
                             Fz=G[f'fp_vy_{s}'].values[sl], Fx=-G[f'fp_vz_{s}'].values[sl])
                    if any(np.isnan(c[k]).any() for k in ('knee', 'ankle', 'mknee', 'mankle')): continue
                    c = {k: np.interp(q, np.linspace(0, 1, b - a), v) for k, v in c.items()}
                    dt = T / 100
                    c['pknee'] = -c['mknee'] * np.gradient(np.radians(c['knee']), dt); c['pankle'] = -c['mankle'] * np.gradient(np.radians(c['ankle']), dt)
                    S.setdefault(case, []).append((T, c))
    for case, L in S.items():
        d = dict(sub=sub, task=case, M=mass, T=np.median([x[0] for x in L]), n=len(L)); d.update({k: np.nanmedian([x[1][k] for x in L], 0) for k in L[0][1]})
        d['Fz'] = d['Fz'] / mass; d['Fx'] = d['Fx'] / mass; R.append(d)
    print(sub, None if mass is None else round(mass, 1), {k: (len(v), round(np.median([x[1]['mankle'].max() for x in v]), 2), round(np.median([x[1]['mknee'].max() for x in v]), 2)) for k, v in S.items()}, flush=True)
np.savez_compressed('data/molinaro.npz', **{k: np.array([d[k] for d in R]) for k in R[0]})
