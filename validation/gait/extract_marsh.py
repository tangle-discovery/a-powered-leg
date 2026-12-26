"""Marsh, Haake & Goldfarb 2026 (Zenodo 18675888, CC BY 4.0): three people with an above-knee amputation,
prosthetic-side knee (the file has no ankle), mean stride per trial. usage: python extract_marsh.py file.mat"""
import sys, numpy as np, scipy.io as sio
D = sio.loadmat(sys.argv[1], squeeze_me=True, struct_as_record=False)['Vicon_Data_Struct']; q = np.linspace(0, 1, 101); R = []
for i in (1, 2, 3):
    P = getattr(D, f'Participant_{i}'); S = {'L': 'Left', 'R': 'Right'}[P.prosthesis_leg_side[0]]; M = float(P.body_weight_kg)
    v = [P.self_select_speed_m_s, P.intermediate_speed_m_s, P.max_safe_speed_m_s]; pass
    for t in range(1, 10):
        T = getattr(P, f'Trial_{t}', None)
        if T is None: continue
        fz = abs(getattr(T, f'{S}_Treadmill_Vertical_Force_N'))[::5]; on = np.where((fz[:-1] < .05 * M * 9.81) & (fz[1:] >= .05 * M * 9.81))[0]
        g = lambda n: getattr(T, f'{S}_{n}')[:, 0].astype(float)
        try: K, MK, PK = g('Knee_Angle'), g('Knee_Moment'), g('Knee_Power')
        except AttributeError: continue
        ank = getattr(T, f'{S}_Ankle_Center_Position_Treadmill_Frame').astype(float)
        L = [(a, b) for a, b in zip(on[:-1], on[1:]) if 140 < b - a < 400]
        c = lambda y: np.nanmedian([np.interp(q, np.linspace(0, 1, b - a), y[a:b]) for a, b in L if b <= len(y)], 0)
        # belt speed = speed of the foot while it is flat on the belt
        vb = np.median([np.abs((ank[a + 50] - ank[a + 25])).max() / .125 for a, b in L]); vb = vb / 1000 if vb > 50 else vb
        R.append(dict(sub=i, trial=t, M=M, n=len(L), v=vb, T=np.median([b - a for a, b in L]) / 200, knee=c(K), mknee=c(MK) / M, pknee=c(PK) / M, Fz=c(fz) / M, speeds=v))
        r = R[-1]; print(i, t, len(L), 'v %.2f' % vb, 'T %.2f' % r['T'], *('%s %.2f/%.2f' % (k, r[k].max(), r[k].min()) for k in ('knee', 'mknee', 'pknee', 'Fz')))
np.savez_compressed('data/marsh.npz', **{k: np.array([r[k] for r in R]) for k in R[0]})
