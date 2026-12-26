# python walker/check/toe_people.py : from the foot unloaded (under 5 % of body weight) to its toe travelling (over 0.5 m/s), in people: Lencioni 2019, level strides, adults. The toe is put 0.115 of body height ahead of the ankle along the measured foot (assumed, as in the walker); the curves have 101 points a stride, so one step is 9 to 16 ms.
import numpy as np, os
z = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../analysis/gait/data/lencioni_strides.npz')); s = np.linspace(0, 100, 101); L = (z['task'] == 0) & (z['age'] >= 18)
def cross(y, i, lim): return i - 1 + (lim - y[i - 1]) / (y[i] - y[i - 1])
gap, v, ids, lost = [], [], [], 0
for n in np.where(L)[0]:
    T, H = float(z['T'][n]), float(z['H'][n]); th = z['th_ft'][n]; tx = z['ax'][n] + .115 * H * np.cos(th); vx = np.gradient(tx, s / 100 * T); f = z['Fz'][n] / 9.81
    j = np.where(f[:80] > .05)[0].max() + 1; off = cross(f, j, .05); k = np.where((s > off - 8) & (vx > .5))[0]
    if len(k) == 0 or k[0] < 5: lost += 1; continue
    gap.append((cross(vx, k[0], .5) - off) / 100 * T * 1000); v.append(z['v'][n]); ids.append(z['sub'][n])
gap, v, ids = map(np.array, (gap, v, ids)); print('strides left out:', lost)
for a, b in ((.7, .9), (1.0, 1.2)):
    k = (v >= a) & (v < b); p = [np.median(gap[k & (ids == u)]) for u in np.unique(ids[k])]; print(f'{a} to {b} m/s: {k.sum()} strides, {len(p)} adults: one middle value per person, 10th {np.quantile(p, .1):.0f}, middle {np.median(p):.0f}, 90th {np.quantile(p, .9):.0f} ms (minus: the toe travels before the foot is unloaded)')
