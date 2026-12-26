"""SEWING: seams, hems, stitches, pockets and wear of the shorts and the shirt, drawn once as pictures of the flat cloth (numpy only) and used by the high and the light model alike.
  sheet(shape) -> height in mm, colour factor, thread mask. The cloth lies as cloth.shorts_faces says: v downwards, u from the side seam, metres."""
import os, numpy as np
def noise(shape, cell, rng, oct=3):                              # smooth noise -1..1, cell in pixels (one number or two)
    c = np.array([cell, cell] if np.isscalar(cell) else cell, float); out = np.zeros(shape); amp = 1.; tot = 0
    for _ in range(oct):
        g = rng.normal(size=(int(shape[0] / c[0]) + 3, int(shape[1] / c[1]) + 3)); y = np.arange(shape[0]) / c[0]; x = np.arange(shape[1]) / c[1]; i, j = y.astype(int), x.astype(int); fy, fx = (y - i), (x - j); fy, fx = (fy * fy * (3 - 2 * fy))[:, None], (fx * fx * (3 - 2 * fx))[None]
        out += amp * ((g[i][:, j] * (1 - fx) + g[i][:, j + 1] * fx) * (1 - fy) + (g[i + 1][:, j] * (1 - fx) + g[i + 1][:, j + 1] * fx) * fy); tot += amp; amp *= .5; c = np.maximum(c / 2, 1.)
    return out / tot / .7
class Sheet:
    def __init__(s, w, h, res, seed=1):                          # size in metres, pixels per metre
        s.res = res; s.shape = (int(h * res), int(w * res)); s.H = np.zeros(s.shape, "f4"); s.C = np.ones(s.shape, "f4"); s.M = np.zeros(s.shape, "f4"); s.rng = np.random.default_rng(seed); s.puck = noise(s.shape, .008 * res, s.rng, 2).astype("f4"); s.fine = noise(s.shape, .0035 * res, s.rng, 2).astype("f4")
    def near(s, P, r):
        """for the pixels within r of the line P (points, metres): slices, signed distance (left of the way is +), length along the line"""
        P = np.asarray(P, float); x0, y0 = ((P.min(0) - r) * s.res).astype(int); x1, y1 = ((P.max(0) + r) * s.res).astype(int) + 1; x0, y0 = max(x0, 0), max(y0, 0); x1, y1 = min(x1, s.shape[1]), min(y1, s.shape[0])
        if x1 <= x0 or y1 <= y0: return None
        X = (np.arange(x0, x1) + .5) / s.res; Y = (np.arange(y0, y1) + .5) / s.res; best = np.full((y1 - y0, x1 - x0), 1e9, "f4"); D = np.full(best.shape, 1e3, "f4"); S = np.zeros(best.shape, "f4"); l0 = 0.
        for a, b in zip(P[:-1], P[1:]):
            d = b - a; L = np.hypot(*d) + 1e-12; d = d / L; lo, hi = np.minimum(a, b) - r, np.maximum(a, b) + r; i0, i1 = np.searchsorted(Y, [lo[1], hi[1]]); j0, j1 = np.searchsorted(X, [lo[0], hi[0]])
            if i1 > i0 and j1 > j0:
                k = (slice(i0, i1), slice(j0, j1)); px, py = X[None, j0:j1] - a[0], Y[i0:i1, None] - a[1]; t = px * d[0] + py * d[1]; tc = np.clip(t, 0, L); q = np.hypot(px - tc * d[0], py - tc * d[1]); m = q < best[k]; best[k] = np.where(m, q, best[k]); D[k] = np.where(m, np.sign(px * d[1] - py * d[0]) * q, D[k]); S[k] = np.where(m, l0 + tc, S[k])
            l0 += L
        return (slice(y0, y1), slice(x0, x1)), D, S
    def stitch(s, P, off=0., pitch=.0032, puck=.45, wide=.00042):
        q = s.near(P, abs(off) + .010)
        if q is None: return
        k, D, S = q; d = D - off; g = np.exp(-(d / .0011) ** 2); f = (S / pitch) % 1; on = np.clip((.40 - np.abs(f - .5)) / .06, 0, 1) * np.clip((wide - np.abs(d)) / .00018, 0, 1)
        s.H[k] += -.22 * g - .15 * np.exp(-(d / .0007) ** 2 - ((np.abs(f - .5) - .5) / .13) ** 2) + on * .42 * np.sqrt(np.clip(1 - (d / wide) ** 2, 0, 1)); s.H[k] += puck * s.puck[k] * np.exp(-(d / .0048) ** 2); s.C[k] *= 1 - .16 * np.exp(-(d / .0009) ** 2) * (1 - on); s.M[k] = np.maximum(s.M[k], on)
    def fold(s, P, w, h=.55, wear=.12):
        """a second layer of cloth on the left of P, w wide: its two edges show, the outer one is rubbed pale"""
        q = s.near(P, w + .004)
        if q is None: return
        k, D, S = q; e = .0006; s.H[k] += h * np.clip((D + e) / (2 * e), 0, 1) * np.clip((w - D + e * 2) / (4 * e), 0, 1); rub = np.exp(-((D - .0004) / .0009) ** 2); s.C[k] *= 1 + wear * rub * np.clip(.7 + .8 * s.fine[k], 0, 1.6); s.C[k] *= 1 - .22 * np.exp(-((D + .0007) / .0006) ** 2)
    def seam(s, P, w=.010):                                      # felled seam: a flat double band, two rows of stitches
        s.fold(P, w); s.stitch(P, .0016); s.stitch(P, w - .0016)
    def line(s, P, w=.0008, d=-.8): 
        q = s.near(P, .004)
        if q: k, D, S = q; s.H[k] += d * np.exp(-(D / w) ** 2); s.C[k] *= 1 - .45 * np.exp(-(D / w) ** 2)
    def tack(s, p, l=.009, a=90.):                               # bar tack: a short dense bar of thread where pockets tear
        d = np.array([np.cos(np.radians(a)), np.sin(np.radians(a))]) * l / 2; k, D, S = s.near(np.array([p - d, p + d]), .003); on = np.clip((.0011 - np.abs(D)) / .0003, 0, 1); s.H[k] += on * (.55 + .2 * np.sin(S / .0005 * 2 * np.pi)); s.M[k] = np.maximum(s.M[k], on)
    def crumple(s, amp=1., seed=8):
        """what a day of sitting, kneeling and pockets full of screws presses into cotton: a net of soft ridges and sharper creases, large and small, not the same everywhere. The ridges are rubbed pale, the bottoms of the creases stay dark"""
        import relief
        rg = np.random.default_rng(seed); r = s.res; k = 4; sh = tuple(int(np.ceil(q / k)) for q in s.shape); big = lambda a: np.repeat(np.repeat(a, k, 0), k, 1)[:s.shape[0], :s.shape[1]]
        def blur(a): 
            for ax in (0, 1): a = (np.roll(a, 1, ax) + 2 * a + np.roll(a, -1, ax)) / 4
            return a
        soft = lambda cell, e, o=2: np.sqrt(relief.noise(sh, np.array(cell) * r / k, rg, o) ** 2 + e * e); where = np.clip(.55 + .8 * relief.noise(sh, .11 * r / k, rg, 2), .15, 1.3); a = soft((.050, .085), .05); b = soft((.020, .030), .06); c = soft((.009, .012), .08, 1)
        h = where * (1.9 * (.45 - a) + .85 * (.45 - b) * np.clip(where, .3, 1) + .30 * (.45 - c)); up = where * np.clip(1 - (a / .16) ** 2, 0, 1) + .5 * np.clip(1 - (b / .14) ** 2, 0, 1) * where
        h, up = [blur(blur(blur(big(q)))) for q in (h, up)]; s.H += (amp * h).astype("f4"); s.C *= (1 + .085 * up * (.7 + .5 * s.fine) - .05 * np.clip(-h, 0, 1)).astype("f4")
def shorts(idx, X, SHEET, res, faces):
    """the two halves on one sheet"""
    m, n = idx.shape[1] - 1, idx.shape[2] - 1; F, U, _ = faces(idx, X); sh = Sheet(SHEET, SHEET, res); nf = len(F) // 2; UP = int(np.argmax(idx[0, :, 0] == idx[0, :, n]))
    for h in (0, 1):
        u = U[h * nf:(h + 1) * nf]; u = u if h == 0 else u[:, ::-1]; G = np.zeros((m + 1, n + 1, 2)); u = u.reshape(m, n, 4, 2); G[:-1, :-1], G[1:, :-1], G[1:, 1:], G[:-1, 1:] = u[:, :, 0], u[:, :, 1], u[:, :, 2], u[:, :, 3]; G = np.stack([G[..., 0] * SHEET, (1 - G[..., 1]) * SHEET], -1)       # metres on the sheet
        col = lambda j, a=0, b=m: G[a:b + 1, j]; row = lambda i, a=0, b=n: G[i, a:b + 1]; c = n // 2; up = np.array([0, -1.]); y = lambda v: G[0, c, 1] + v; x = lambda q: G[0, c, 0] + q
        hem = row(m)[::-1]; sh.fold(hem, -0.0, 0) if 0 else None; hm = hem.copy(); q = sh.near(hem, .030); k, D, S = q; D = np.abs(D); sh.H[k] += .55 * np.clip((.0245 - D) / .0012, 0, 1) + .8 * np.exp(-(D / .0016) ** 2); rope = np.sin((S - D * .9) / .0078 * 2 * np.pi + 1.5 * sh.puck[k] + 2.2 * np.sin(S / .043 + 1.3 * np.sin(S / .019))) * np.exp(-((D - .012) / .009) ** 2) * np.clip(.42 + .5 * np.sin(S / .061 + 1.7) + .35 * np.sin(S / .023), .0, 1.1); sh.H[k] += .16 * rope; sh.C[k] *= 1 + .22 * np.exp(-(D / .0014) ** 2) + .075 * rope; sh.C[k] *= 1 - .25 * np.exp(-((D - .0253) / .0006) ** 2)
        up_ = hem + np.array([0, -.0225]); sh.stitch(up_, 0, puck=.6)
        sh.seam(col(c, 1), .010)                                  # outer side
        for j, sd in ((0, 1), (n, -1)):                          # middle front, middle back, and inside of the leg
            P = col(j); sg = sd
            P2 = P if sg < 0 else P[::-1]; sh.seam(P2 + np.array([sd * .0004, 0]), .009)
        wb = G[4] if False else np.c_[G[0, :, 0], np.full(n + 1, y(.040))]; sh.fold(wb[::-1], .040 if False else .038, .8); sh.stitch(wb, -.0016 if False else .0016, puck=.7); sh.stitch(wb, -.034, puck=.4)
        a = np.linspace(0, 1, 24); 
        # slanted front pocket
        p0, p1 = np.array([x(-.135), y(.041)]), np.array([x(-.003), y(.190)]); P = p0 + (p1 - p0) * a[:, None] + np.c_[np.zeros(24), .012 * np.sin(np.pi * a)]; sh.line(P, .0009, -.9); sh.fold(P, .013, .6, .25) ; sh.stitch(P, .0018); sh.stitch(P, .0082); sh.tack(P[1]); sh.tack(P[-2] + np.array([-.004, 0]), a=20)
        # patch pocket behind
        q = np.array([[x(.060), y(.100)], [x(.060), y(.235)], [x(.075), y(.250)], [x(.175), y(.250)], [x(.190), y(.235)], [x(.190), y(.100)]])
        k0, k1 = slice(int(q[:, 1].min() * res), int(q[:, 1].max() * res)), slice(int(q[:, 0].min() * res), int(q[:, 0].max() * res)); sh.fold(q[::-1], .0, 0) if 0 else None; sh.H[k0, k1] += .6; sh.fold(q, -.0, 0) if 0 else None
        q1 = q; sh.stitch(q1[::-1] if False else q1, .0016 if False else -.0, puck=.5); top = np.array([[x(.060), y(.104)], [x(.190), y(.104)]]); sh.line(top - [0, .004], .001, -.9); sh.stitch(top, 0); sh.stitch(top + [0, .014], 0)
        if h == 0: fly = np.array([[G[0, 0, 0] + .036, y(.042)], [G[0, 0, 0] + .036, y(.140)], [G[0, 0, 0] + .031, y(.165)], [G[0, 0, 0] + .018, y(.183)], [G[0, 0, 0] + .003, y(.190)]]); sh.stitch(fly); sh.stitch(fly + [-.006, 0], 0); sh.tack(fly[3], a=30)
    sh.crumple(2.); cl = noise(sh.shape, .11 * res, sh.rng, 4); sh.C *= (1 + .045 * cl + .025 * sh.fine).astype("f4"); return sh
def pocket(w, hgt, flap, res, seed=5):
    """a pocket on the thigh and its flap, as flat pieces: the pocket fills the sheet below, the flap above"""
    sh = Sheet(w, hgt + flap, res, seed); e = .002
    P = np.array([[e, flap + e], [e, flap + hgt - e], [w - e, flap + hgt - e], [w - e, flap + e]]); sh.stitch(P, 0, puck=.6); sh.stitch(P + [[.006, 0], [.006, -.006], [-.006, -.006], [-.006, 0]], 0, puck=.4)
    f = np.array([[e, .001], [e, flap - e], [w - e, flap - e], [w - e, .001]]); sh.stitch(f + [[.0015, 0], [.0015, -.0015], [-.0015, -.0015], [-.0015, 0]], 0, puck=.6); sh.stitch(f + [[.008, 0], [.008, -.008], [-.008, -.008], [-.008, 0]], 0, puck=.4); sh.stitch(np.array([[e, .004], [w - e, .004]]), 0); sh.stitch(np.array([[e, .010], [w - e, .010]]), 0)
    for x in (.007, w - .007): sh.tack(np.array([x, flap + .006]))
    sh.crumple(1.8, 12); d = np.minimum(np.minimum(np.arange(sh.shape[1]), sh.shape[1] - 1 - np.arange(sh.shape[1]))[None], np.inf) / res; yy = np.arange(sh.shape[0])[:, None] / res; rub = np.exp(-(np.minimum(d, np.minimum(np.abs(yy - flap), np.abs(yy - flap - hgt))) / .0012) ** 2); sh.C *= (1 + .22 * rub * np.clip(.6 + .8 * sh.fine, 0, 1.5)).astype("f4"); sh.C *= (1 + .04 * noise(sh.shape, .05 * res, sh.rng, 3)).astype("f4"); return sh
def save(sh, name):
    """height as 16-bit grey (0 to 6 mm, zero at 3), colour factor and thread in one picture"""
    from struct import pack; import zlib
    h, w = sh.shape; a = ((np.clip(sh.H, -3, 3) + 3) / 6 * 65535).astype(">u2"); raw = np.concatenate([np.zeros((h, 1), "u1"), a.view("u1").reshape(h, w * 2)], 1).tobytes(); ch = lambda t, d: pack(">I", len(d)) + t + d + pack(">I", zlib.crc32(t + d) & 0xffffffff)
    open(name + "_h.png", "wb").write(b"\x89PNG\r\n\x1a\n" + ch(b"IHDR", pack(">IIBBBBB", w, h, 16, 0, 0, 0, 0)) + ch(b"IDAT", zlib.compress(raw, 4)) + ch(b"IEND", b""))
    b = np.stack([np.clip(sh.C * .5, 0, 1), np.clip(sh.M, 0, 1), sh.M * 0], -1); b = (b * 255 + .5).astype("u1"); raw = np.concatenate([np.zeros((h, 1), "u1"), b.reshape(h, w * 3)], 1).tobytes(); open(name + "_c.png", "wb").write(b"\x89PNG\r\n\x1a\n" + ch(b"IHDR", pack(">IIBBBBB", w, h, 8, 2, 0, 0, 0)) + ch(b"IDAT", zlib.compress(raw, 4)) + ch(b"IEND", b""))
