# python walker/train/sole.py X... : height of the drawn sole's underside over the floor, foot flat, mm, at these places (mm ahead of the ankle axis; minus: behind). From the committed solids' mesh: the lower hull of the tread, on which the sole rolls.
import subprocess, io, sys, os, json, numpy as np
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); z = np.load(io.BytesIO(subprocess.check_output(['git', '-C', R, 'show', 'HEAD:v2/mesh/foot.npz']))); v = z['outsole:v'] / 1000.; f = v[:, 2].min(); out = {}
P = v[np.argsort(v[:, 0])][:, [0, 2]]; H = []      # the lower hull: the line on which the sole rolls
for q in P:
    while len(H) > 1 and (H[-1][0] - H[-2][0]) * (q[1] - H[-2][1]) - (H[-1][1] - H[-2][1]) * (q[0] - H[-2][0]) <= 0: H.pop()
    H.append(q)
H = np.array(H)
for a in sys.argv[1:]: out[a] = round(float(np.interp(float(a), H[:, 0], H[:, 1]) - f), 1)
print(json.dumps(dict(height_mm=out, front_mm=round(float(v[:, 0].max()), 1), back_mm=round(float(v[:, 0].min()), 1), lowest_mm=round(float(f), 1))))
