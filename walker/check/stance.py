# python walker/check/stance.py : how long people stand on a foot, % of the stride, from the 560 published level strides in analysis/gait/data (Lencioni 2019, CC0). Foot on the ground: vertical force over 0.3 N/kg. Adults, one mean per person.
import numpy as np, os
z = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../analysis/gait/data/lencioni_strides.npz')); st = []
for f in z['Fz']: j = np.where(f[:80] > .3)[0].max(); st.append(j + (f[j] - .3) / (f[j] - f[j + 1] + 1e-9))
st = np.array(st); L = (z['task'] == 0) & (z['age'] >= 18)
for a, b in ((.7, .9), (1.0, 1.2)):
    k = L & (z['v'] >= a) & (z['v'] < b); p = [st[k & (z['sub'] == u)].mean() for u in np.unique(z['sub'][k])]; m, s = np.mean(p), np.std(p, ddof=1); print(f'{a} to {b} m/s: {len(p)} adults, mean {m:.1f}, SD {s:.1f}, mean -2 SD to +2 SD: {m - 2 * s:.1f} to {m + 2 * s:.1f}')
