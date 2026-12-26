"""Read the vector curves of King et al. 2019 (CC BY 4.0) Fig. 6 and 9, elevating strategy, tripped leg.
usage: python extract_king.py paper.pdf   ->  data/king2019_elevating.json"""
import sys, json, warnings, numpy as np; warnings.simplefilter('ignore'); import pymupdf
d = pymupdf.open(sys.argv[1])
# axis calibration from the printed tick marks [pt]: x of 0 and 200 %, y of zero, pt per unit
P = {'hip_deg': (9, 149.23, 224.04, 154.57, 20.69 / 50), 'knee_deg': (9, 257.98, 332.80, 155.86, 17.735 / 50), 'ankle_deg': (9, 368.71, 443.52, 138.33, 12.42 / 20),
     'hip_Nm': (12, 153.50, 228.67, 247.85, 14.263 / 100), 'knee_Nm': (12, 259.93, 335.10, 247.87, 14.263 / 100), 'ankle_Nm': (12, 369.86, 445.03, 236.44, 9.983 / 50)}
x = np.linspace(0, 200, 401); out = {'pct_stride': x.tolist()}
def pts(g):
    Q = []
    for it in g['items']:
        if it[0] == 'l': Q += [it[1], it[2]]
        elif it[0] == 'c':
            for s in np.linspace(0, 1, 9): Q.append(pymupdf.Point(*[sum(c * p[i] for c, p in zip(((1-s)**3, 3*s*(1-s)**2, 3*s*s*(1-s), s**3), it[1:])) for i in (0, 1)]))
    return np.array([[p.x, p.y] for p in Q])
for k, (pg, x0, x2, y0, u) in P.items():
    for nm, w in (('', 1.2), ('_unperturbed', .6)):
        c = [g for g in d[pg].get_drawings() if g['width'] and abs(g['width'] - w) < .05 and len(g['items']) > 5 and abs(g['rect'].x0 - x0) < 1.5 and abs(y0 - g['rect'].y0) < 45 and g['rect'].y1 < y0 + 30]
        assert len(c) == 1, (k, nm, len(c))
        q = pts(c[0]); X = (q[:, 0] - x0) / (x2 - x0) * 200; Y = (y0 - q[:, 1]) / u; o = np.argsort(X, kind='stable')
        out[k + nm] = np.round(np.interp(x, X[o], Y[o], right=np.nan if nm else None), 3).tolist()
json.dump(out, open('data/king2019_elevating.json', 'w'))
for k in out: v = np.array(out[k]); print(k, np.nanmax(v), x[np.nanargmax(v)], np.nanmin(v), x[np.nanargmin(v)])
