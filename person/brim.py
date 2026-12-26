"""The outside of the socket as cloth meets it, from the socket's own solids: radius over height and direction.   python person/brim.py   (reads $LEG_OUT or ~/v2/out/socket.npz and v2/out/socket.json, writes person/src/brim.npz; again after every change of the socket). The person is worked out for a right leg and turned over when shown: give the word left once the socket in v2/out is the one for the left leg"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
def main():
    Z = np.load((os.environ.get("LEG_OUT") or os.path.expanduser("~/v2/out")) + "/socket.npz"); J = json.load(open(HERE + "/../v2/out/socket.json")); r = np.random.default_rng(0); Q = []
    for p in J["parts"]:
        if p["id"] + ":v" not in Z.files: continue
        v, f = Z[p["id"] + ":v"].astype(float), Z[p["id"] + ":f"]
        for m in p["T"]:
            m = np.array(m).reshape(3, 4); w = v @ m[:, :3].T + m[:, 3]
            if w[:, 2].max() < 604: continue
            t = w[f]; A = np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1) / 2; n = int(min(A.sum() * 1.5, 300000)) + 1; i = r.choice(len(f), n, p=A / A.sum()); b = r.dirichlet((1, 1, 1), n); Q += [np.einsum("ij,ijk->ik", b, t[i]), w]
    Q = np.concatenate(Q); Q[:, 1] *= -1 if "left" in sys.argv else 1; zs = np.arange(606, 858, 4.); K = 96; a = np.round(np.arctan2(Q[:, 1], Q[:, 0]) / (2 * np.pi / K)).astype(int) % K; h = np.round((Q[:, 2] - zs[0]) / 4).astype(int); ok = (h >= 0) & (h < len(zs)); R = np.zeros((len(zs), K)); np.maximum.at(R, (h[ok], a[ok]), np.hypot(Q[ok, 0], Q[ok, 1]))
    for i in range(1, len(zs)): R[i] = np.where(R[i] > 0, R[i], R[i - 1] - 5)        # over the edge the skin takes over
    for i in range(len(zs)): R[i] = np.maximum(R[i], (np.roll(R[i], 1) + 2 * R[i] + np.roll(R[i], -1)) / 4)
    np.savez_compressed(HERE + "/src/brim.npz", z=zs / 1000, r=R / 1000); print("socket's outside: %d heights, widest %.1f mm at z %.0f" % (len(zs), R.max(), zs[R.max(1).argmax()]))
if __name__ == "__main__": main()
