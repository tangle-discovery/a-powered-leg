"""Raw Lencioni 2019 .mat files -> data/lencioni_strides.npz (101-point strides, adults).
usage: python extract_lencioni.py <folder with SubjectN.mat>"""
import sys, numpy as np, scipy.io as sio
from scipy.signal import butter, filtfilt
RAW = sys.argv[1]; STEP = 0.18   # first step height, Lencioni 2019 (CoP is given in the plate plane, 18 cm below)
q = np.linspace(0, 1, 101)
rows = []
for n in range(1, 51):
    s = sio.loadmat(f'{RAW}/Subject{n}.mat', squeeze_me=True, struct_as_record=False)['s']
    if s.Age < 18: continue
    H, M = s.BH / 100, float(s.BM)
    names = [str(x).strip() for x in s.MarkerVarName]
    stand = np.asarray(s.StandingData.Ang, float)
    for d in s.Data:
        task = d.Task.strip()
        if task not in ('Walking', 'StepUp', 'StepDown'): continue
        side = d.Foot.strip()[0] + 'x'
        mk = lambda m: (d.Marker[names.index('X' + side + m)], d.Marker[names.index('Y' + side + m)])
        P = {m: np.array(mk(m), float) for m in ('LatMal', 'LatCon', 'Meta5', 'Heel')}
        if any(np.isnan(v).any() for v in P.values()) or np.isnan(np.asarray(d.Ang, float)[[3, 6, 9]]).any() \
           or np.isnan(np.asarray(d.Mom, float)[[0, 3, 6]]).any(): continue
        fk = float(s.KinFreq); b, a = butter(2, 6 / (fk / 2) / 0.802)
        P = {k: filtfilt(b, a, v, axis=1) for k, v in P.items()}
        psis = d.Marker[names.index('XPsis')]; psis = psis[~np.isnan(psis)]
        if len(psis) < 10: continue
        sg = np.sign(psis[-1] - psis[0])
        nk = d.Marker.shape[1]; T = (nk - 1) / fk; tk = np.arange(nk) / fk
        F = np.asarray(d.Grf, float); tg = np.arange(F.shape[1]) / float(s.GrfFreq) + d.TimeStampGrf - d.TimeStampKin
        ok = ~np.isnan(F[:4]).any(0); F = F[:, ok]; tg = tg[ok]
        r = lambda v: np.interp(q * T, tk, v)
        ax, az = P['LatMal'][0] * sg, P['LatMal'][1]
        zg = STEP if task != 'Walking' else 0.0
        fz, fx = F[1], F[0] * sg
        cop = F[3] / 1000 * sg + np.where(fz > 20, fx / np.maximum(fz, 20), 0) * (zg - F[4] / 1000)
        axg, azg = np.interp(tg, tk, ax), np.interp(tg, tk, az)
        mw = np.where(fz > 20, fz * (cop - axg) + fx * (azg - zg), 0)
        gi = lambda v: np.interp(q * T, tg, v, left=0, right=0) / M
        lev = (cop - axg)[(fz > 0.3 * fz.max())]
        if len(lev) == 0 or lev.min() < -.15 or lev.max() > .32 or fz.max() < .7 * M * 9.81: continue  # bad plate hit
        kx, kz = P['LatCon'][0] * sg, P['LatCon'][1]; mx, mz = P['Meta5'][0] * sg, P['Meta5'][1]
        A, Mo, Pw = np.asarray(d.Ang, float), np.asarray(d.Mom, float), np.asarray(d.Pwr, float)
        rows.append(dict(sub=n, age=s.Age, M=M, H=H, task={'Walking': 0, 'StepUp': 1, 'StepDown': 2}[task],
            v=float(d.speed), T=T, L=float(d.strideLength),
            ls=np.hypot(kx - ax, kz - az).mean() / H, lmt=np.hypot(mx - ax, mz - az).mean() / H,
            ax=r(ax - ax[0]), az=r(az) - zg, th_sh=np.unwrap(np.arctan2(r(kx - ax), r(kz - az))),
            th_ft=np.unwrap(np.arctan2(r(mz - az), r(mx - ax))),
            Fx=gi(fx), Fz=gi(fz), Mw=gi(mw),
            hip=A[3], knee=A[6], ank=A[9] - stand[9], mhip=Mo[0], mknee=Mo[3], mank=Mo[6],
            phip=Pw[0], pknee=Pw[1], pank=Pw[2]))
np.savez_compressed('data/lencioni_strides.npz', **{k: np.array([r[k] for r in rows], dtype=np.float32) for k in rows[0]})
t = np.array([r['task'] for r in rows]); print('strides level/up/down', [(t == i).sum() for i in range(3)], 'adults', len({r['sub'] for r in rows}))
