"""Reznick 2021 Normalized.mat -> subject-mean strides (level 0.8/1.0/1.2 m/s; stair angles at 4 inclines).
usage: python extract_reznick.py Normalized.mat"""
import sys, h5py, numpy as np
f = h5py.File(sys.argv[1]); N = f['Normalized']; q = np.linspace(0, 1, 101); p = np.linspace(0, 1, 150)
R = []; r = lambda v: np.interp(q, p, v)
for s in N:
    P = N[s]['ParticipantDetails'][()]; name = [''.join(map(chr, f[c][()].ravel())) for c in P[0]]
    val = {n: f[c][()].ravel()[0] for n, c in zip(name, P[1]) if n != 'ParticipantName'}
    M, H = float(val['Bodymass']), float(val['Height']) / 1000
    def add(x, task, v, T, stair=0):
        m = lambda k, c=0: r(np.nanmean(x[k][()][:, c], 0))
        d = dict(sub=s, M=M, H=H, task=task, v=v, stair=stair, T=T, knee=m('jointAngles/KneeAngles'), ankle=m('jointAngles/AnkleAngles'), hip=m('jointAngles/HipAngles'))
        nan = np.full(101, np.nan)
        if task == 'level':
            d.update(mknee=-m('jointMoments/KneeMoment'), mankle=-m('jointMoments/AnkleMoment'), mhip=-m('jointMoments/HipMoment'),
                     pknee=-m('jointPowers/KneePower'), pankle=-m('jointPowers/AnklePower'),
                     Fz=-m('forceplates/Force', 2) / M, Fx=-m('forceplates/Force', 1) / M)
            # CoP forward of the lateral ankle marker; strides are stored left leg first, then right
            # CoP is in the plate's own frame: only its travel relative to the ankle is usable, so the
            # mean over 15-50 % of the stride is removed here and compared mean-free.
            cop = x['forceplates/CoP'][()][:, 1] / 1000; fz = -x['forceplates/Force'][()][:, 2]
            mk = np.concatenate([x['markers'][L + 'ANK'][()][:, 1] for L in 'LR'])
            e = np.where(fz > .15 * M * 9.81, cop - mk, np.nan); best = e - np.nanmean(e[:, 22:75], 1, keepdims=True)
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter('ignore'); mean = np.nanmedian(np.array(best), 0)
            ok = ~np.isnan(mean); d['cop'] = np.where(np.interp(q, p, ok.astype(float)) > .99, np.interp(q, p[ok], mean[ok]) if ok.any() else np.nan, np.nan)
        else: d.update({k: nan for k in ('mknee', 'mankle', 'mhip', 'pknee', 'pankle', 'Fz', 'Fx', 'cop')})
        R.append(d)
    nan0 = np.full(150, np.nan)
    for sp, v in (('s0x8', .8), ('s1', 1.), ('s1x2', 1.2)):
        x = N[s]['Walk'][sp]['i0']; add(x, 'level', v, float(np.nanmean(x['events/StrideDetails'][2])) / 100)
    for inc in ('20', '25', '30', '35'):
        for pre, t in (('i', 'stair_up'), ('in', 'stair_down')):
            try: x = N[s]['Stair']['s3'][pre + inc]
            except KeyError: continue
            T = np.nan
            if 'events' in x and 'StrideDetails' in x['events']:
                T = float(np.nanmean(x['events/StrideDetails'][2])) / 100
            add(x, t, np.nan, T, int(inc))
np.savez_compressed('data/reznick.npz', **{k: np.array([d[k] for d in R]) for k in R[0]})
for d in R[:3]: print(d['sub'], d['v'], d['M'], d['H'], d['T'], np.nanmax(d['mankle']), np.round(d['cop'][::6], 3), np.round(d['Fz'][::10], 1))
