"""fall.py under guard: python person/watch.py job.npz out.npz. A run ends itself, with the reason, once its cloth has left him; fall.py itself ends on values that are not numbers.
It stands beside fall.py and not in it, because fall.py's text is part of the key under which solved cloth is kept."""
import os, sys, numpy as np, fall; from scipy.spatial import cKDTree
FAR, FAST = float(os.environ.get("CLOTH_FAR", .40)), 40.      # metres from the nearest point of what it lies on; metres a second. Worn cloth stood up to 92 mm off him (start of the walk)
frame, count, most = fall.frame, 0, 0.
def watched(X, U, *a):
    global count, most
    frame(X, U, *a); count += 1
    if count % 5: return
    d = cKDTree(a[7][::3]).query(X[::5], workers=-1)[0].max(); v = np.abs(U).max(); most = max(most, d)
    if not (d < FAR and v < FAST): raise SystemExit("cloth flew off at picture %d: %.2f m from him, %.0f m/s. Ended, nothing kept" % (count, d, v))
if __name__ == "__main__": fall.frame = watched; X = fall.run(dict(np.load(sys.argv[1]))); print("  cloth never farther than %.0f mm from what it lies on (ends at %.0f)" % (1000 * most, 1000 * FAR), flush=True); np.savez(sys.argv[2], X=X)
