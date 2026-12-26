"""A cloth solver: position based dynamics with many short steps (Macklin and others 2016, "XPBD"), compiled by numba, on as many processors as there are.
  python person/fall.py job.npz out.npz       called by cloth.py; runs outside Blender, in the cad environment
Cloth is points joined along its threads (stiff), across them (soft) and over two threads (bending). It rubs on the body and cannot pass through it or through itself. The body may stand (settle, move, hold) or move through any number of pictures ("frames": body and belt at every picture, "fps"); then every picture of the cloth is given back.
Threads are sorted into groups that share no point, so all threads of one group are solved at the same time and the result does not depend on the number of processors."""
import os, sys, time, numpy as np, numba
from numba import njit, prange
from scipy.spatial import cKDTree
numba.set_num_threads(min(int(os.environ.get("FARM_CPUS") or 3), numba.config.NUMBA_NUM_THREADS))
@njit(cache=True)
def colours(E, n):
    used = np.zeros(n, np.uint64); c = np.zeros(len(E), np.int64); one = np.uint64(1)
    for e in range(len(E)):
        m = used[E[e, 0]] | used[E[e, 1]]; k = 0
        while (m >> np.uint64(k)) & one: k += 1
        c[e] = k; b = one << np.uint64(k); used[E[e, 0]] |= b; used[E[e, 1]] |= b
    return c
@njit(cache=True, fastmath=True, parallel=True)
def frame(X, U, im, E, L, al, wmin, off, B0, B1, N1, T, cand, gap, mu, P0, P1, pw, start, other, prest, rs, mus, sub, dt, g, drag):
    n = len(X); h = dt / sub; Y = X.copy(); D = np.zeros_like(X); h2 = h * h
    for s in range(sub):
        t = (s + 1.) / sub
        for i in prange(n):
            for k in range(3): Y[i, k] = X[i, k]
            if im[i] > 0:
                U[i, 2] += -g * h
                for k in range(3): U[i, k] *= drag; X[i, k] += U[i, k] * h
            if pw[i] > 0:                                       # sewn or belted to the body
                for k in range(3): q = P0[i, k] + (P1[i, k] - P0[i, k]) * t; X[i, k] += (q - X[i, k]) * pw[i]
        for c in range(len(off) - 1):
            for e in prange(off[c], off[c + 1]):
                i = E[e, 0]; j = E[e, 1]; w = im[i] + im[j]
                if w == 0: continue
                dx = X[i, 0] - X[j, 0]; dy = X[i, 1] - X[j, 1]; dz = X[i, 2] - X[j, 2]; d = np.sqrt(dx*dx + dy*dy + dz*dz) + 1e-12; q = d - L[e]
                if wmin[e] and q > 0: continue                   # bending only pushes apart
                q = -q / (w + al[e] / h2) / d; a = im[i] * q; b = im[j] * q; X[i, 0] += a*dx; X[i, 1] += a*dy; X[i, 2] += a*dz; X[j, 0] -= b*dx; X[j, 1] -= b*dy; X[j, 2] -= b*dz
        for i in prange(n):                                    # cloth on cloth
            ax = 0.; ay = 0.; az = 0.; m = 0
            if im[i] > 0:
                for e in range(start[i], start[i + 1]):
                    j = other[e]; dx = X[i, 0] - X[j, 0]; dy = X[i, 1] - X[j, 1]; dz = X[i, 2] - X[j, 2]; d2 = dx*dx + dy*dy + dz*dz; r = min(rs, prest[e])
                    if d2 < r * r and d2 > 1e-14:
                        d = np.sqrt(d2); q = (r - d) / d * im[i] / (im[i] + im[j]); ax += q*dx - ((X[i, 0] - Y[i, 0]) - (X[j, 0] - Y[j, 0])) * mus * .5; ay += q*dy - ((X[i, 1] - Y[i, 1]) - (X[j, 1] - Y[j, 1])) * mus * .5; az += q*dz - ((X[i, 2] - Y[i, 2]) - (X[j, 2] - Y[j, 2])) * mus * .5; m += 1
            q = 1. / max(1., m * .6); D[i, 0] = ax*q; D[i, 1] = ay*q; D[i, 2] = az*q
        for i in prange(n):
            if im[i] == 0: continue
            for k in range(3): X[i, k] += D[i, k]
            best = 1e9; bf = -1; bu = 0.; bv = 0.; bw = 0.; px = X[i, 0]; py = X[i, 1]; pz = X[i, 2]; bx = 0.; by = 0.; bz = 0.
            for c in range(cand.shape[1]):
                f = cand[i, c]; a = T[f, 0]; b = T[f, 1]; e = T[f, 2]
                ax = B0[a, 0] + (B1[a, 0] - B0[a, 0]) * t; ay = B0[a, 1] + (B1[a, 1] - B0[a, 1]) * t; az = B0[a, 2] + (B1[a, 2] - B0[a, 2]) * t
                ux = B0[b, 0] + (B1[b, 0] - B0[b, 0]) * t - ax; uy = B0[b, 1] + (B1[b, 1] - B0[b, 1]) * t - ay; uz = B0[b, 2] + (B1[b, 2] - B0[b, 2]) * t - az
                vx = B0[e, 0] + (B1[e, 0] - B0[e, 0]) * t - ax; vy = B0[e, 1] + (B1[e, 1] - B0[e, 1]) * t - ay; vz = B0[e, 2] + (B1[e, 2] - B0[e, 2]) * t - az
                wx = px - ax; wy = py - ay; wz = pz - az; d1 = ux*wx + uy*wy + uz*wz; d2 = vx*wx + vy*wy + vz*wz; uu = ux*ux + uy*uy + uz*uz; vv = vx*vx + vy*vy + vz*vz; uv = ux*vx + uy*vy + uz*vz
                de = uu * vv - uv * uv + 1e-20; v = (vv * d1 - uv * d2) / de; w = (uu * d2 - uv * d1) / de
                if v < 0 or w < 0 or v + w > 1:                  # nearest point on the three edges
                    r1 = min(1., max(0., d1 / (uu + 1e-20))); r2 = min(1., max(0., d2 / (vv + 1e-20))); lx = vx - ux; ly = vy - uy; lz = vz - uz; r3 = min(1., max(0., (lx*(wx - ux) + ly*(wy - uy) + lz*(wz - uz)) / (lx*lx + ly*ly + lz*lz + 1e-20)))
                    e1 = (wx - r1*ux)**2 + (wy - r1*uy)**2 + (wz - r1*uz)**2; e2 = (wx - r2*vx)**2 + (wy - r2*vy)**2 + (wz - r2*vz)**2; e3 = (wx - ux - r3*lx)**2 + (wy - uy - r3*ly)**2 + (wz - uz - r3*lz)**2
                    if e1 <= e2 and e1 <= e3: v = r1; w = 0.
                    elif e2 <= e3: v = 0.; w = r2
                    else: v = 1 - r3; w = r3
                qx = ax + v*ux + w*vx; qy = ay + v*uy + w*vy; qz = az + v*uz + w*vz; dd = (px - qx)**2 + (py - qy)**2 + (pz - qz)**2
                if dd < best: best = dd; bf = f; bu = 1 - v - w; bv = v; bw = w; bx = qx; by = qy; bz = qz
            if best > .003: continue
            a = T[bf, 0]; b = T[bf, 1]; e = T[bf, 2]; nx = bu*N1[a, 0] + bv*N1[b, 0] + bw*N1[e, 0]; ny = bu*N1[a, 1] + bv*N1[b, 1] + bw*N1[e, 1]; nz = bu*N1[a, 2] + bv*N1[b, 2] + bw*N1[e, 2]; m2 = np.sqrt(nx*nx + ny*ny + nz*nz) + 1e-12; nx /= m2; ny /= m2; nz /= m2
            d = (px - bx)*nx + (py - by)*ny + (pz - bz)*nz
            if d < gap and d > -.045:
                p = gap - d; X[i, 0] += nx*p; X[i, 1] += ny*p; X[i, 2] += nz*p
                mx = X[i, 0] - Y[i, 0] - (bu*(B1[a, 0] - B0[a, 0]) + bv*(B1[b, 0] - B0[b, 0]) + bw*(B1[e, 0] - B0[e, 0])) / sub; my = X[i, 1] - Y[i, 1] - (bu*(B1[a, 1] - B0[a, 1]) + bv*(B1[b, 1] - B0[b, 1]) + bw*(B1[e, 1] - B0[e, 1])) / sub; mz = X[i, 2] - Y[i, 2] - (bu*(B1[a, 2] - B0[a, 2]) + bv*(B1[b, 2] - B0[b, 2]) + bw*(B1[e, 2] - B0[e, 2])) / sub
                q = mx*nx + my*ny + mz*nz; mx -= q*nx; my -= q*ny; mz -= q*nz; l = np.sqrt(mx*mx + my*my + mz*mz) + 1e-12; q = min(1., mu * p / l + .02); X[i, 0] -= mx*q; X[i, 1] -= my*q; X[i, 2] -= mz*q
        for i in prange(n):
            if im[i] > 0:
                for k in range(3): U[i, k] = (X[i, k] - Y[i, k]) / h
                v = np.sqrt(U[i, 0]**2 + U[i, 1]**2 + U[i, 2]**2)
                if v > 8.: U[i, 0] *= 8. / v; U[i, 1] *= 8. / v; U[i, 2] *= 8. / v
def links(F, n):
    """threads, diagonals, and pairs two threads apart, for any mesh of four-sided faces"""
    F = np.asarray(F); e = np.sort(np.concatenate([F[:, [k, (k + 1) % 4]] for k in range(4)]), 1); e = e[e[:, 0] != e[:, 1]]; e = np.unique(e, axis=0); diag = np.concatenate([F[:, [0, 2]], F[:, [1, 3]]]); diag = np.unique(np.sort(diag[diag[:, 0] != diag[:, 1]], 1), axis=0)
    nb = [set() for _ in range(n)]; face = [set() for _ in range(n)]
    for a, b in e.tolist(): nb[a].add(b); nb[b].add(a)
    for k, f in enumerate(F.tolist()):
        for i in f: face[i].add(k)
    two = []
    for i in range(n):
        if len(nb[i]) not in (3, 4): continue
        q = sorted(nb[i])
        for a in range(len(q)):
            for b in range(a + 1, len(q)):
                if not (face[i] & face[q[a]] & face[q[b]]): two.append((q[a], i, q[b]))
    return e, diag, np.array(two)
def normals(V, T):
    n = np.cross(V[T[:, 1]] - V[T[:, 0]], V[T[:, 2]] - V[T[:, 0]]); N = np.stack([sum(np.bincount(T[:, k], n[:, j], len(V)) for k in range(3)) for j in range(3)], 1); return N / (np.linalg.norm(N, axis=1, keepdims=True) + 1e-12)
def run(Z):
    X = Z["X"].astype("f8").copy(); F = Z["F"]; R = Z["rest"].astype("f8") if "rest" in Z else X.copy(); p = {k[2:]: float(Z[k]) for k in Z if k.startswith("p_")}; keys = Z["shell"]; T = Z["shell_T"].astype("i8"); pk = Z["pin_at"]; pw = Z["pin"].astype("f8"); n = len(X); t0 = time.time()
    e, dg, two = links(F, n); ln = lambda q, Y: np.linalg.norm(Y[q[:, 0]] - Y[q[:, 1]], axis=1); gr = p.get("grow", 1.); el = ln(e, R) * gr; dl = ln(dg, R) * gr; b2 = two[:, [0, 2]]; fl = (ln(two[:, [0, 1]], R) + ln(two[:, [1, 2]], R)) * gr
    if "memory" in Z: mem = Z["mem_w"][two[:, 1]] if "mem_w" in Z else p.get("mem", .6); fl = fl * (1 - mem) + mem * np.minimum(ln(b2, Z["memory"].astype("f8")), fl)       # creases that stay from sitting and kneeling
    if "tight" in Z: tg = Z["tight"]; el *= .5 * (tg[e[:, 0]] + tg[e[:, 1]]); dl *= .5 * (tg[dg[:, 0]] + tg[dg[:, 1]]); fl *= tg[two[:, 1]]                    # hems and bands are shorter than the cloth they hold
    st = Z["stiff"] if "stiff" in Z else np.ones(n); E = np.concatenate([e, dg, b2]).astype("i8"); L = np.concatenate([el, dl, fl]); al = np.concatenate([np.full(len(e), 1 / p["stretch"]), np.full(len(dg), 1 / p["shear"]), 1 / (p["bend"] * st[two[:, 1]])]); wm = np.concatenate([np.zeros(len(e) + len(dg), bool), np.ones(len(b2), bool)])
    im = np.ones(n); im[pw >= 1] = 0; o = np.random.default_rng(0).permutation(len(E)); E, L, al, wm = E[o], L[o], al[o], wm[o]; c = colours(E, n); o = np.lexsort((E[:, 0], c)); E, L, al, wm = E[o], L[o], al[o], wm[o]; off = np.r_[0, np.cumsum(np.bincount(c))]; U = np.zeros_like(X); K = len(keys); film = "p_fps" in Z
    mv, rs, st0 = int(p["move"]), int(p["hold"]), int(p["settle"]); nn = K - 1 if film else st0 + mv + rs; dt = 1 / p.get("fps", 30.); out = [X.copy()] if film else None; keep = int(p.get("keep", 0))
    def at(f, A): i = min(int(f * (K - 1)), K - 2); r = f * (K - 1) - i; return A[i].astype("f8") * (1 - r) + A[i + 1].astype("f8") * r
    X[im == 0] = pk[0][im == 0]
    for q in range(nn):
        if film: B0, B1, P0, P1 = (A[i].astype("f8") for A, i in ((keys, q), (keys, q + 1), (pk, q), (pk, q + 1)))
        else: f0, f1 = np.clip((q - st0) / mv, 0, 1), np.clip((q + 1 - st0) / mv, 0, 1); B0, B1, P0, P1 = at(f0, keys), at(f1, keys), at(f0, pk), at(f1, pk)
        N1 = normals(B1, T); mid = ((B0 + B1) / 2)[T].mean(1); Xq = X + U * dt * .5; _, cand = cKDTree(mid).query(Xq, k=10, workers=-1)
        for v in (1, 2) if "side" in Z else ():                   # where an arm lies against the trunk, the sleeve knows only the arm and the rest of the shirt only the trunk
            g = np.where(Z["shell_side"] != 3 - v)[0]; k = np.where(Z["side"] == v)[0]; cand[k] = g[cKDTree(mid[g]).query(Xq[k], k=10, workers=-1)[1]]
        pr = cKDTree(X).query_pairs(p["self"] * 1.8, output_type="ndarray"); rl = np.linalg.norm(R[pr[:, 0]] - R[pr[:, 1]], axis=1); k = rl > p["self"] * 1.6; pr, rl = pr[k].reshape(-1, 2), rl[k]; a = np.r_[pr[:, 0], pr[:, 1]]; b = np.r_[pr[:, 1], pr[:, 0]]; o = np.lexsort((b, a)); start = np.r_[0, np.cumsum(np.bincount(a, minlength=n))]
        frame(X, U, im, E, L, al, wm, off, B0, B1, N1, T, cand.astype("i8"), p["gap"], p["mu"], P0, P1, pw, start.astype("i8"), b[o].astype("i8"), np.r_[rl, rl][o], p["self"], .3, int(p["sub"]), dt, 9.81, p.get("drag", .9992) if film or q < nn - 14 else .985)
        if film: out.append(X.copy())
        if not np.isfinite(X).all(): raise SystemExit("cloth broke at picture %d" % q)
    s = ln(e, X) / np.maximum(el, 1e-9); print("  %d points, %d frames, %d groups, %d processors, %.0f s; threads against their cut length: middle %.3f, one in a hundred over %.3f; last speed %.3f m/s" % (n, nn, len(off) - 1, numba.get_num_threads(), time.time() - t0, np.median(s), np.quantile(s, .99), np.abs(U).mean()), flush=True); return np.array(out[keep:], "f4") if film else X
if __name__ == "__main__": np.savez(sys.argv[2], X=run(dict(np.load(sys.argv[1]))))
