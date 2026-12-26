"""Joint work per stride: model against held-out data [J/kg]. Writes work.json"""
import os, sys, json, numpy as np
from validate import load, gait
out = []
for src, lab, act, v, H, Y, T in load():
    if act != 'level': continue
    g = gait(75, v, act, height=H); q = np.linspace(0, 1, 101)
    for j in ('knee', 'ankle'):
        y = Y[f'{j}_W_per_kg']; y = np.array([r for r in y if np.isfinite(r).all() and abs(r).max() > .3]); w = lambda p, T: (np.trapezoid(np.maximum(p, 0), q) * T, np.trapezoid(np.minimum(p, 0), q) * T)
        d = np.array([w(r, T) for r in y]); m = w(g[f'{j}_W_per_kg'], g['stride_s'])
        out.append(dict(data=src, case=lab, joint=j, model_pos=round(m[0], 3), data_pos=round(d[:, 0].mean(), 3), data_pos_sd=round(d[:, 0].std(ddof=1), 3), model_neg=round(m[1], 3), data_neg=round(d[:, 1].mean(), 3), data_neg_sd=round(d[:, 1].std(ddof=1), 3)))
json.dump(out, open('work.json', 'w'), indent=0)
for o in out: print(*o.values())
