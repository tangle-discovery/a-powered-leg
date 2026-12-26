"""python making/why/steps.py SECTION [step ..] [--write]      tests the reasons of building steps on the drawn solids, many at once. Claims, one line for each sentence, stand in making/why/claims/SECTION.json: {step: [[test, what, ..], ..]}; the whole sentence must be covered by its tests, or it is not listed there and is cut.
python making/why/steps.py SECTION --look [step ..]         for each step: which later pieces would block its way if they were there already, and which earlier pieces could no longer come if this one were there first. From this a reader finds what a sentence can claim.
Tests (pieces by kind, kdrive's own by short name; dir: a = along the drive's screw towards its nut, b = back, r, q = across it, or x y z numbers):
 before Y [dir]     (dir: the way in, where none is recorded) with Y in its place the step's own way in is blocked; without Y it is free among the pieces that stand on its bench at that time
 after X [dir]      the other way round: were this step's piece there first, X could not come in by its recorded way; without it X's way is free
 stops X dir [by]   X, pushed along dir, stops within .3 mm at this step's piece (or at `by`); with that piece taken out it goes at least .1 mm further against all other pieces of the section
 turns X by [n]     X, turned about the drive, is stopped by the piece within n degrees (15); without it by nothing among the others within 30
 parts A B          this step's piece alone lies between A and B: it touches both (.1), they do not touch each other
 same NAME          shown by another script; NAME is its command, and the two results follow
How a way is judged: both solids are looked at along the way in lines .1 mm apart. The piece is blocked if on some line a point of the other stands ahead of a point of it, over a patch at least .3 mm wide. Not the method of order/prove.py (rays from the corners of the meshes); with page/.cache/ways.json at hand the two are compared.
Only straight ways (a screw counts as straight along its axis). Nothing here was built."""
import sys, glob, re
import numba as nb
from solids import *
AX = {"kdrive": ((-30., 0, 308.), (-.02018102, 0, .99979634)), "adrive": ((-20., 0, 198.), (-.23822153, 0, -.97121084))}; PX = .1
@nb.njit(cache=True)
def draw(T, u0, v0, nu, nv, px, lo, hi):
    for t in range(T.shape[0]):
        a, b, c = T[t, 0], T[t, 1], T[t, 2]; D = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])
        if abs(D) < 1e-9: continue
        i0 = max(0, int(np.ceil((min(a[0], b[0], c[0]) - u0) / px))); i1 = min(nu - 1, int(np.floor((max(a[0], b[0], c[0]) - u0) / px))); j0 = max(0, int(np.ceil((min(a[1], b[1], c[1]) - v0) / px))); j1 = min(nv - 1, int(np.floor((max(a[1], b[1], c[1]) - v0) / px)))
        for i in range(i0, i1 + 1):
            for j in range(j0, j1 + 1):
                x, y = u0 + i * px - a[0], v0 + j * px - a[1]; s = (x * (c[1] - a[1]) - (c[0] - a[0]) * y) / D; r = ((b[0] - a[0]) * y - x * (b[1] - a[1])) / D
                if s < -1e-9 or r < -1e-9 or s + r > 1 + 1e-9: continue
                w = a[2] + s * (b[2] - a[2]) + r * (c[2] - a[2])
                if w < lo[i, j]: lo[i, j] = w
                if w > hi[i, j]: hi[i, j] = w
@nb.njit(cache=True)
def leads(T, u0, v0, nu, nv, px, D, N, K):
    """for every line the depths at which the pushed thing's surface looks forward"""
    for t in range(T.shape[0]):
        a, b, c = T[t, 0], T[t, 1], T[t, 2]; A = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])
        if A < 1e-9: continue
        i0 = max(0, int(np.ceil((min(a[0], b[0], c[0]) - u0) / px))); i1 = min(nu - 1, int(np.floor((max(a[0], b[0], c[0]) - u0) / px))); j0 = max(0, int(np.ceil((min(a[1], b[1], c[1]) - v0) / px))); j1 = min(nv - 1, int(np.floor((max(a[1], b[1], c[1]) - v0) / px)))
        for i in range(i0, i1 + 1):
            for j in range(j0, j1 + 1):
                x, y = u0 + i * px - a[0], v0 + j * px - a[1]; s = (x * (c[1] - a[1]) - (c[0] - a[0]) * y) / A; r = ((b[0] - a[0]) * y - x * (b[1] - a[1])) / A
                if s < -1e-9 or r < -1e-9 or s + r > 1 + 1e-9: continue
                if K > 0: D[i, j, N[i, j]] = a[2] + s * (b[2] - a[2]) + r * (c[2] - a[2])
                N[i, j] += 1
@nb.njit(cache=True)
def meets(T, u0, v0, nu, nv, px, D, N, out, tol):
    """for every line how far the pushed thing goes until it meets a surface of the other that looks back at it"""
    for t in range(T.shape[0]):
        a, b, c = T[t, 0], T[t, 1], T[t, 2]; A = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1])
        if A > -1e-9: continue
        i0 = max(0, int(np.ceil((min(a[0], b[0], c[0]) - u0) / px))); i1 = min(nu - 1, int(np.floor((max(a[0], b[0], c[0]) - u0) / px))); j0 = max(0, int(np.ceil((min(a[1], b[1], c[1]) - v0) / px))); j1 = min(nv - 1, int(np.floor((max(a[1], b[1], c[1]) - v0) / px)))
        for i in range(i0, i1 + 1):
            for j in range(j0, j1 + 1):
                if N[i, j] == 0: continue
                x, y = u0 + i * px - a[0], v0 + j * px - a[1]; s = (x * (c[1] - a[1]) - (c[0] - a[0]) * y) / A; r = ((b[0] - a[0]) * y - x * (b[1] - a[1])) / A
                if s < -1e-9 or r < -1e-9 or s + r > 1 + 1e-9: continue
                w = a[2] + s * (b[2] - a[2]) + r * (c[2] - a[2])
                for k in range(N[i, j]):
                    g = w - D[i, j, k]
                    if g > -tol and g < out[i, j]: out[i, j] = g if g > 0 else 0.
class Section:
    def __init__(self, m, *more):
        self.m = m; self.S = Solids(m, *more); self.O = json.load(open(f"{R}/order/{m}.json")); self.steps = [s for s in self.O["steps"] if s.get("id")]; self.at, self.home, self.tri = {}, {}, {}; self.benches = {}
        for n, s in enumerate(self.steps):
            P = self.pieces(s.get("add") or []); self.benches.setdefault(s.get("bench"), []).extend(P)
            for p in P: self.at.setdefault(p, n)
        self.soft = {f"{q}/{x['id']}" for q in {k.split("/")[0] for k in self.S} for x in json.load(open(f"{R}/v2/out/{q}.json"))["parts"] if re.search("rubber|silicone|felt|cloth|gaiter|textile|foam", str(x.get("material") or x.get("mat") or ""))}      # what gives way is not a wall
        self.p, self.ax = (np.array(q, float) for q in AX.get(m, ((0, 0, 0), (0, 0, 1))))
        r = np.cross(self.ax, [0, 1., 0]); self.dirs = dict(a=self.ax, b=-self.ax, r=r / np.linalg.norm(r), q=np.array([0, 1., 0]))
    def full(self, k): return k if "/" in k else f"{self.m}/{k}"
    def pieces(self, names):
        """names of pieces, one for each solid: kind[n]; a bench stands for all that was put on it so far"""
        out = []
        for a in names:
            if a.startswith("bench:"): out += self.benches.get(a[6:], []); continue
            a = self.full(a); k, _, n = a.partition("["); out += [f"{k}[{n[:-1]}]"] if n else [f"{k}[{i}]" for i in range(len(self.S.get(k, [])))]
        return out
    def solid(self, p): k, _, n = p.partition("["); return self.S[k][int(n[:-1])]
    def tris(self, p):
        if p not in self.tri: m = self.solid(p).to_mesh(); self.tri[p] = np.asarray(m.vert_properties, float)[:, :3][np.asarray(m.tri_verts)]
        return self.tri[p]
    def hit(self, P, e, Y):
        """P (pieces) goes out along e: {piece of Y: patch in mm2 where it stands ahead of P}"""
        P = [p for p in P if p.partition("[")[0] not in self.soft]
        if not P: return {}
        e = np.array(e, float) / np.linalg.norm(e); u = np.cross(e, [0, 0, 1.] if abs(e[2]) < .9 else [0, 1., 0]); u /= np.linalg.norm(u); M = np.stack([u, np.cross(e, u), e]); T = np.concatenate([self.tris(p) for p in P]) @ M.T; c0, c1 = T.reshape(-1, 3).min(0), T.reshape(-1, 3).max(0); nu, nv = (int((c1[i] - c0[i]) / PX) + 2 for i in (0, 1)); u0, v0 = c0[0] + PX * .37, c0[1] + PX * .41; lo, hi = np.full((nu, nv), 1e9), np.full((nu, nv), -1e9); draw(T, u0, v0, nu, nv, PX, lo, hi); out = {}
        for y in Y:
            if y in P or y.partition("[")[0] in self.soft: continue
            Q = self.tris(y) @ M.T; q0, q1 = Q.reshape(-1, 3).min(0), Q.reshape(-1, 3).max(0)
            if (q0[:2] > c1[:2]).any() or (q1[:2] < c0[:2]).any() or q1[2] < c0[2]: continue
            l2, h2 = np.full((nu, nv), 1e9), np.full((nu, nv), -1e9); draw(Q, u0, v0, nu, nv, PX, l2, h2); b = h2 > lo + .05
            b = b & (lo < 1e8); core = b[1:-1, 1:-1].copy()
            for i in (0, 1, 2):
                for j in (0, 1, 2): core &= b[i:i + nu - 2, j:j + nv - 2]
            if core.any(): out[y] = round(float(b.sum()) * PX * PX, 2)
        return out
    def travel(self, X, d, Y, far=5.):
        """X (pieces) pushed along d: (mm until it meets the first of Y over a patch .3 mm wide, which) or (None, None)"""
        d = np.array(d, float) / np.linalg.norm(d); u = np.cross(d, [0, 0, 1.] if abs(d[2]) < .9 else [0, 1., 0]); u /= np.linalg.norm(u); M = np.stack([u, np.cross(d, u), d]); T = np.concatenate([self.tris(p) for p in X]) @ M.T; c0, c1 = T.reshape(-1, 3).min(0), T.reshape(-1, 3).max(0); nu, nv = (int((c1[i] - c0[i]) / PX) + 2 for i in (0, 1)); u0, v0 = c0[0] + PX * .37, c0[1] + PX * .41; N = np.zeros((nu, nv), np.int64); leads(T, u0, v0, nu, nv, PX, np.zeros((nu, nv, 1), np.float32), N, 0); K = int(N.max()) + 1; D, N = np.zeros((nu, nv, K), np.float32), np.zeros((nu, nv), np.int64); leads(T, u0, v0, nu, nv, PX, D, N, K); best = (None, None)
        for y in Y:
            if y in X or y.partition("[")[0] in self.soft: continue
            Q = self.tris(y) @ M.T; q0, q1 = Q.reshape(-1, 3).min(0), Q.reshape(-1, 3).max(0)
            if (q0[:2] > c1[:2]).any() or (q1[:2] < c0[:2]).any() or q1[2] < c0[2] or q0[2] > c1[2] + far: continue
            o = np.full((nu, nv), 1e9); meets(Q, u0, v0, nu, nv, PX, D, N, o, .06); w = o[1:-1, 1:-1].copy()
            for i in (0, 1, 2):
                for j in (0, 1, 2): w = np.maximum(w, o[i:i + nu - 2, j:j + nv - 2])
            g = float(w.min()) if w.size else 1e9
            if g <= far and (best[0] is None or g < best[0]): best = (round(g, 2), y)
        return best
    def step(self, i): return next((n, s) for n, s in enumerate(self.steps) if s["id"] == i)
    def ways(self, s, d=None):
        """[(pieces that go together, way out)] of a step; d: a way given by hand"""
        P = [q for a in (s.get("add") or []) for q in [self.pieces([a])]]; w = d if d is not None else s.get("along")
        if w is None: return []
        if isinstance(w[0], (list, tuple)): L = [p for g in P for p in g]; return [([p], -np.array(v, float)) for p, v in zip(L, w)]
        w = -np.array(w, float); own = s.get("along_own")
        if d is None and s.get("way") == "turns" and own is not None: return [([p], -(np.array(json_T(self, p))[:3, :3] @ np.array(own, float))) for g in P for p in g]
        return [([p for g in P for p in g], w)] if any(a.startswith("bench:") for a in s.get("add") or []) else [([p], w) for g in P for p in g]
    def there(self, n):
        """what stands on the bench of step n before it"""
        b = self.steps[n].get("bench"); out = []
        for s in self.steps[:n]:
            if s.get("bench") == b: out += self.pieces(s.get("add") or [])
        return out
    def dir(self, d): return self.dirs[d] if isinstance(d, str) else np.array(d, float)
    # the tests: (holds?, what was seen)
    def before(self, i, ys, d=None):
        n, s = self.step(i); Y = self.pieces([ys] if isinstance(ys, str) else ys); W = self.ways(s, None if d is None else self.dir(d)); L = lambda A: ", ".join(sorted({a.split("/")[1].split("[")[0] for a in A}))
        if not W: return False, "no straight way recorded"
        early = [y for y in Y if self.at.get(y, -1) < n]; b, f = {}, {}
        for P, e in W: b.update(self.hit(P, e, Y)); f.update(self.hit(P, e, [q for q in self.there(n) if q not in Y]))
        return bool(b) and not f and not early, f"way in with {L(Y)} in place: " + (f"blocked over {sum(b.values()):.1f} mm2" if b else "free") + "; without: " + (f"blocked by {L(f)}" if f else "free") + (f"; {L(early)} comes earlier" if early else "")
    def after(self, i, xs, d=None):
        n, s = self.step(i); mine = self.pieces(s.get("add") or []); X = self.pieces([xs] if isinstance(xs, str) else xs); done, b, f = set(), 0., {}; L = lambda A: ", ".join(sorted({a.split("/")[1].split("[")[0] for a in A})); late = [x for x in X if self.at.get(x, 1e9) > n]
        same = [m for m, t in enumerate(self.steps) if t.get("bench") == s.get("bench") and set(self.pieces(t.get("add") or [])) & set(X)]
        for m, t in enumerate(self.steps):
            g = self.pieces(t.get("add") or [])
            if not set(g) & set(X) or set(g) & done or same and m not in same: continue
            done |= set(g)
            for P, e in self.ways(t, None if d is None else self.dir(d)): b += sum(self.hit(P, e, [q for q in mine if q not in P]).values()); f.update(self.hit(P, e, [q for q in self.there(m) if q not in P and q not in mine]))
        return b > 0 and not f and not late, f"were it there first, the way in of {L(X)} would be " + (f"blocked over {b:.1f} mm2" if b else "free") + "; without it: " + (f"blocked by {L(f)}" if f else "free") + ("; but that piece comes later" if late else "")
    def group(self, names):
        g = {}
        for p in self.pieces([names] if isinstance(names, str) else names): g.setdefault(p, []).append(self.solid(p))
        return g
    def scene(self, n, X, B):
        """what stands together at the moment when the last of X and B has come: the bench that holds them all"""
        need = set(X) | set(B); at = {}
        for m, s in enumerate(self.steps):
            g = self.pieces_then(m); b = at.setdefault(s.get("bench"), set()); b |= set(g)
            if need <= b and m >= n: return b - need, s["id"]
        return {p for p in self.at} - need, "the end"
    def pieces_then(self, m):
        out = []
        for a in self.steps[m].get("add") or []: out += self.stood(a[6:], m) if a.startswith("bench:") else self.pieces([a])
        return out
    def stood(self, bench, m): return [p for s in self.steps[:m] if s.get("bench") == bench for p in self.pieces(s.get("add") or [])]
    def names(self, x):
        """pieces by kind; bench:NAME is here all that is ever put on that bench, with the benches that come onto it"""
        out = []
        for a in [x] if isinstance(x, str) else x: out += [p for s in self.steps if s.get("bench") == a[6:] for p in self.names(s.get("add") or [])] if a.startswith("bench:") else self.pieces([a])
        return list(dict.fromkeys(out))
    def stops(self, i, xs, d, by=None):
        n, s = self.step(i); X = self.names(xs); mine = [p for p in self.names(by if by is not None else s.get("add") or []) if p not in X]; rest, when = self.scene(n, X, mine); d = self.dir(d); L = lambda y: y.split("/")[1].split("[")[0]
        t, y = self.travel(X, d, mine); t2, y2 = self.travel(X, d, rest); name = L(X[0]) + (" and what is joined to it" if len({x.partition("[")[0] for x in X}) > 1 else "")
        return t is not None and t <= .3 and (t2 is None or t2 >= t + .1), f"{name} pushed on: with it in place stops after " + (f"{t} mm" if t is not None else "more than 5 mm") + "; taken out: " + (f"{t2} mm, then {L(y2)}" if t2 is not None else "free for 5 mm")
    def turns(self, i, xs, by=None, most=15):
        s = self.step(i)[1]; B = [q for v in self.group(by if by is not None else s["add"]).values() for q in v]; X = [self.solid(p) for p in self.names(xs)]; names = set(self.names(xs)) | set(self.pieces([by] if isinstance(by, str) else by or s["add"])); rest = [self.solid(p) for p in self.scene(self.step(i)[0], self.names(xs), self.names(by if by is not None else s["add"]))[0] if p not in names and p.partition("[")[0] not in self.soft]
        def first(Y, m, st):
            for t in np.arange(st, m + .01, st):
                if turn(X, Y, self.p, self.ax, t, step=t)[0] > .3: return float(t)
        a, b = first(B, most, 1.), first([q for q in rest if any(near(x, q, 2.) for x in X)], 30., 3.)
        if "--more" in sys.argv and b: print("   stopped by", [p for p in self.scene(self.step(i)[0], self.names(xs), self.names(by if by is not None else s["add"]))[0] if turn(X, [self.solid(p)], self.p, self.ax, b, step=b)[0] > .3])
        return a is not None and (b is None or b > a + 3), f"turned about the drive: with it in place stops after {a} degrees; taken out: " + (f"{b:.0f} degrees" if b else "nothing in 30 degrees")
    def parts(self, i, a, b):
        g = lambda n: [q for v in self.group(n).values() for q in v]; me = [q for v in self.group(self.step(i)[1]["add"]).values() for q in v]; x, y, z = gap(me, g(a), 3), gap(me, g(b), 3), gap(g(a), g(b), 3)
        return x < .1 and y < .1 and z > max(x, y) + .05, f"{x:.2f} mm from {a}, {y:.2f} from {b}; those two stay {z:.2f} apart, and only it stands between"
    def same(self, i, cmd, saw): return True, saw
_T = {}
def json_T(S, p):
    k, _, n = p.partition("["); m, kind = k.split("/")
    if m not in _T: _T[m] = {q["id"]: q["T"] for q in json.load(open(f"{R}/v2/out/{m}.json"))["parts"]}
    return np.array(_T[m][kind][int(n[:-1])], float).reshape(3, 4)
def pagecheck(A):
    """the page's own list of what stands in the way, for the same steps: {step: set of kinds that come later and hit}"""
    f = R + "/page/.cache/ways.json"
    if not os.path.exists(f): return {}
    w = json.load(open(f)); out = {}
    for B in w["benches"].values():
        at = {}
        for j, e in enumerate(B["events"]):
            for u in e["units"]: at.setdefault(u, (j, e["step"]))
        for j, e in enumerate(B["events"]): out.setdefault(e["step"], set()).update(at[h[0]][1] for h in e.get("hit") or [] if h[0] in at and at[h[0]][0] > j)
    return out
def main(a):
    import hashlib; write, look = "--write" in a, "--look" in a; a = [x for x in a if not x.startswith("--")]; m, want = a[0], a[1:]; A = Section(m); sign = lambda t: hashlib.sha1(" ".join(t.split()).encode()).hexdigest()[:10]; short = lambda L: sorted({x.split("/")[1].split("[")[0] for x in L})
    if "--page" in sys.argv:                                              # the same question answered by the page's build, for the steps both can judge
        page, n3, odd = pagecheck(A), [0, 0, 0], []
        for n, s in enumerate(A.steps):
            W = A.ways(s)
            if not W or s["id"] not in page: continue
            mine = set(A.names(s.get("add") or [])); idx = {p: x["id"] for x in A.steps[n + 1:] if x.get("bench") == s.get("bench") for p in A.names(x.get("add") or []) if p not in mine}; h = {}
            for P, e in W: h.update(A.hit(P, e, idx))
            me, you = {idx[p] for p in h}, {x for x in page[s["id"]] if x in idx.values()}; n3 = [n3[0] + len(me & you), n3[1] + len(me - you), n3[2] + len(you - me)]
            if me != you: odd.append((s["id"], "only here", sorted(me - you), "only the page", sorted(you - me)))
        print(f"a later step's piece stands in the way of an earlier one: both say so {n3[0]} times, only this script {n3[1]}, only the page {n3[2]}"); [print("  ", *o) for o in odd]; return
    if look:
        page = pagecheck(A); agree = [0, 0, 0]
        for n, s in enumerate(A.steps):
            if want and s["id"] not in want or not s.get("why"): continue
            W = A.ways(s); mine = A.pieces(s.get("add") or []); later = [p for p, k in A.at.items() if k > n and p not in mine]; b, f = {}, {}
            for P, e in W: b.update(A.hit(P, e, later)); f.update(A.hit(P, e, A.there(n)))
            print(s["id"], "+".join(short(mine))[:50], "|", s["why"][:100], "| later ones that would block it:", short(b)[:12] or ("nothing" if W else "no straight way"), "| on its bench and in its way:", short(f) or "nothing"); sys.stdout.flush()
        return
    C = json.load(open(f"{R}/making/why/claims/{m}.json")); out, good, bad = {}, 0, 0
    for i, tests in C.items():
        if i.startswith("_") or want and i not in want: continue
        s = A.step(i)[1]; res = []
        for t in tests: res.append(getattr(A, t[0])(i, *t[1:]))
        ok = all(r[0] for r in res); good += ok; bad += not ok; print("HOLDS " if ok else "FAILS ", i, "|", s["why"], "|", " // ".join(r[1] for r in res), flush=True)
        if ok: out["step/" + i] = {"words": sign(s["why"]), "how": "taken out", "by": f"python making/why/steps.py {m} {i}" if tests[0][0] != "same" else tests[0][1], "saw": " // ".join(r[1] for r in res), "written": "after"}
    print(good, "hold,", bad, "fail, of", sum(1 for s in A.steps if s.get("why")), "steps with a reason")
    if write:
        f = f"{R}/making/why/{m}-steps.json"; json.dump({**{"step/" + s["id"]: {"words": sign(s["why"]), "how": "cut"} for s in A.steps if s.get("why")}, **out}, open(f, "w"), indent=1, ensure_ascii=False); print("written", f)
if __name__ == "__main__": main(sys.argv[1:])
