// The leg in the hand: turn it, pull at a piece, lay it on the shelf, put it back, open what is itself made of pieces.
import * as T from 'three'; import {cap} from './order.js';
const m4 = p => p ? new T.Matrix4().set(p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], p[9], p[10], p[11], 0, 0, 0, 1) : new T.Matrix4(), ease = t => t < .5 ? 4 * t * t * t : 1 - (2 - 2 * t) ** 3 / 2, clamp = (x, a, b) => Math.min(b, Math.max(a, x)), calm = matchMedia('(prefers-reduced-motion: reduce)');
export class Hand {
  constructor(stage, leg, order, say) {
    this.st = stage; this.leg = leg; this.or = order; this.say = say; this.path = ['leg']; this.shelf = {}; this.fly = []; this.over = new Map(); this.view = {}; this.scroll = 0; this.sel = null; this.lift = -order.o.floor; this.room = stage.room; this.S = 72; this.enter('leg');
  }
  get b() { return this.path[this.path.length - 1]; }
  // ---- what is where
  pieces(b, out = []) { this.or.units(b).forEach((u, i) => { if (this.or.inside(b, i)) this.unitPieces(b, i, out); }); return out; }
  unitPieces(b, i, out = []) { const u = this.or.units(b)[i]; if (u.bench) { const mine = u.mine ||= new Set(u.pieces); for (const w of this.pieces(u.bench)) if (mine.has(w)) out.push(w); } else for (const w of u.pieces) if (this.or.built(w, b)) out.push(w); return out; }
  enter(b) { if (this.G) this.leg.bend(b === 'leg' ? this.enterG : null, this.part);
    const at = this.path.indexOf(b); if (at >= 0) this.path.length = at + 1; else this.path.push(b); this.fly = []; this.over.clear(); this.unlight(); this.sel = null; const all = b === 'leg' && this.or.done.leg.some(d => d) ? this.pieces('leg') : this.or.units(b).flatMap(u => u.pieces), box = this.leg.box(all); this.c = box.getCenter(new T.Vector3()); this.size = box.getSize(new T.Vector3());
    this.v = this.view[b] ||= {yaw: b === 'leg' ? -2.79 : -.5, tilt: b === 'leg' ? .02 : .25, zoom: 1, x: 0, y: 0}; this.shelf[b] ||= []; this.scroll = 0; this.lay(); this.say.where(this.path, this);
  }
  fresh() { for (const b in this.shelf) for (const it of this.shelf[b]) it.box = null; }
  again() { this.fresh(); this.place(); }      // the solids have been changed for better ones; not while he walks on them: then the walk says where every piece stands
  items() { return this.shelf[this.b]; }
  lay() { const on = new Set(), b = this.b; this.where = new Map(); this.or.units(b).forEach((u, i) => { for (const w of this.unitPieces(b, i)) { on.add(w); this.where.set(w, i); } }); for (let w = 0; w < this.leg.n; w++) this.leg.show(w, on.has(w)); this.aim(); this.place(); this.st.touch(); }
  // ---- the lens. The room stays, the leg turns; close up the lens grows longer, so the workshop behind keeps its place
  aim() {
    const s = this.st, v = this.v, j = this.room, D = j.dist * 1000, asp = s.w / s.h, leg = this.b === 'leg', c = s.cam, az = j.az, el = leg ? v.tilt : .02, free = this.free(), R = this.leg.root; const pivot = this.c, hold = leg ? new T.Vector3(pivot.x, pivot.y, pivot.z + this.lift) : s.middle;
    const m = new T.Matrix4().makeTranslation(hold); m.multiply(new T.Matrix4().makeRotationAxis(new T.Vector3(-Math.sin(az), Math.cos(az), 0), leg ? 0 : -v.tilt)); m.multiply(new T.Matrix4().makeRotationZ(v.yaw)); m.multiply(new T.Matrix4().makeTranslation(-pivot.x, -pivot.y, -pivot.z)); R.matrix.copy(m); R.matrixWorldNeedsUpdate = true; R.updateMatrixWorld(true); this.inv = m.clone().invert();
    const fw = new T.Vector3(-Math.cos(el) * Math.cos(az), -Math.cos(el) * Math.sin(az), -Math.sin(el)), r = new T.Vector3().crossVectors(fw, new T.Vector3(0, 0, 1)).normalize(), u = new T.Vector3().crossVectors(r, fw), wide = leg ? Math.max(this.size.x, this.size.y) / 2 : Math.hypot(this.size.x, this.size.y, leg ? 0 : this.size.z) / 2, high = leg ? this.size.z / 2 : Math.min(wide, Math.hypot(this.size.z, Math.max(this.size.x, this.size.y)) / 2), fh = free.h / s.h, fwid = free.w / s.w;
    const half = Math.max(high / fh, wide / asp / fwid) * 1.04 / v.zoom; this.half = half; const mid = {x: ((free.x + free.w / 2) / s.w * 2 - 1) * half * asp, y: (1 - (free.y + free.h / 2) / s.h * 2) * half};
    const t = hold.clone().addScaledVector(r, v.x - mid.x).addScaledVector(u, v.y - mid.y); c.fov = Math.atan(half / D) * 360 / Math.PI; c.aspect = asp; c.position.copy(t).addScaledVector(fw, -D); c.up.set(0, 0, 1); c.lookAt(t); c.updateProjectionMatrix(); c.updateMatrixWorld(); this.r = r; this.u = u; this.fw = fw; const seen = Math.hypot(half, half * asp) * 1.15, own = Math.hypot(wide, high) * 1.25; this.focus = {center: v.zoom > 1.3 ? hold.clone().addScaledVector(r, v.x).addScaledVector(u, v.y) : hold, radius: Math.max(20, Math.min(seen, own))};
  }
  free() { const s = this.st, small = s.w < 760, shelf = this.items().length ? this.S + 26 : 0; return small ? {x: 0, y: 48, w: s.w, h: s.h - 48 - shelf - (POST ? 158 : 106)} : {x: 340, y: 22, w: s.w - 370, h: s.h - 46 - shelf}; }
  slot(i) { const s = this.st, S = this.S, small = s.w < 760, x = (small ? 14 : 28) + S / 2 + i * (S + 10) - this.scroll, y = s.h - S / 2 - 12; return [x, y]; }
  // ---- where every piece stands now
  pose(i) { const d = this.or.done[this.b][i]; return this.turned(m4(this.or.pose(this.b, i)), d ? this.or.benches[this.b].events[this.or.chain[this.b][i][d - 1]] : null, i); }
  // caught in mid-stride the knee and ankle are bent: a way of the records, told for the straight leg, is turned with the group its first piece belongs to
  bend(G) { this.G = G; this.fresh(); this.part ||= Array.from(this.or.kindOf, k => this.or.o.kinds[k].group); for (const g in G || {}) G[g] = {m: G[g].clone(), i: G[g].clone().invert()}; this.leg.bend(G && Object.fromEntries(Object.entries(G).map(([g, q]) => [g, q.m])), this.part); this.enterG = G && Object.fromEntries(Object.entries(G).map(([g, q]) => [g, q.m])); }
  group(e, i) { return this.G && this.b === 'leg' ? this.G[this.part[this.or.units('leg')[e ? e.units[0] : i].pieces[0]]] : null; }
  turned(U, e, i) { const g = this.group(e, i); return g ? U.premultiply(g.m).multiply(g.i) : U; }
  shelved(it, k) {                                                  // on the shelf everything is as large as the shelf allows, seen from the same side as on the leg
    const s = this.st, c = s.cam, [x, y] = this.slot(k), d = 420, h = this.half / (this.room.dist * 1000) * d, a = s.w / s.h, b = it.box ||= this.leg.box(it.units.flatMap(u => this.unitPieces(this.b, u))), z = b.getSize(new T.Vector3()), k_ = this.S * .86 / s.h * 2 * h / Math.max(1e-3, Math.hypot(z.x, z.y, z.z) * .82), o = b.getCenter(new T.Vector3());
    return new T.Matrix4().copy(c.matrixWorld).multiply(new T.Matrix4().makeTranslation((x / s.w * 2 - 1) * h * a, (1 - y / s.h * 2) * h, -d)).multiply(new T.Matrix4().makeRotationX(.35)).multiply(new T.Matrix4().extractRotation(c.matrixWorldInverse)).multiply(new T.Matrix4().makeRotationZ(.35)).multiply(new T.Matrix4().makeScale(k_, k_, k_)).multiply(new T.Matrix4().makeTranslation(-o.x, -o.y, -o.z));
  }
  place() {                                                         // unit by unit; a unit in flight or under a finger stands where that says
    const b = this.b, X = new Map(), root = this.leg.root.matrix; this.leg.closed(b === 'leg' && !this.over.size && !this.items().length && !this.lit && this.or.complete()); this.or.units(b).forEach((u, i) => { if (this.or.inside(b, i)) X.set(i, root.clone().multiply(this.pose(i))); }); this.items().forEach((it, k) => { const m = this.shelved(it, k); for (const i of it.units) X.set(i, m); }); for (const [i, m] of this.over) X.set(i, m);
    const m = new T.Matrix4(), q = new Map(); for (const [w, i] of this.where) { let a = q.get(i); if (!a) { a = this.inv.clone().multiply(X.get(i)); q.set(i, a); } this.leg.set(w, m.multiplyMatrices(a, this.leg.P[w])); }
  }
  // ---- ways
  far(i, d) { const all = this.pieces(this.b), a = this.leg.box(all), z = this.leg.box(this.unitPieces(this.b, i)), D = new T.Vector3(...d).negate(); { const g = this.group(null, i); if (g) D.transformDirection(g.m); } let far = -1e9, near = 1e9; for (let c = 0; c < 8; c++) { const p = x => new T.Vector3(c & 1 ? x.max.x : x.min.x, c & 2 ? x.max.y : x.min.y, c & 4 ? x.max.z : x.min.z).dot(D); far = Math.max(far, p(a)); near = Math.min(near, p(z)); } return clamp(far - near + 12, 30, Math.max(60, this.half * .9)); }
  along(e, i, x, L) { return this.turned(this.along_(e, i, x, L), e, i); }
  along_(e, i, x, L) {                                             // where unit i stands when it has done the share x of event e
    const C = this.or.chain[this.b][i], n = C.indexOf(e.i), P = this.or.units(this.b)[i].poses; if (e.kind === 'arrive') { const d = e.d || this.guess(i); return new T.Matrix4().makeTranslation(-d[0] * L * (1 - x), -d[1] * L * (1 - x), -d[2] * L * (1 - x)).multiply(m4(P[0])); }
    const q = e.q, was = m4(P[n - 1]); if (q[0] === 'slide') return new T.Matrix4().makeTranslation(q[1][0] * x, q[1][1] * x, q[1][2] * x).multiply(was); const p = new T.Vector3(...q[1]), a = new T.Vector3(...q[2]).normalize(), l = q[4] * q[3] * x / 360; return new T.Matrix4().makeTranslation(p.x + a.x * l, p.y + a.y * l, p.z + a.z * l).multiply(new T.Matrix4().makeRotationAxis(a, q[3] * x * Math.PI / 180)).multiply(new T.Matrix4().makeTranslation(-p.x, -p.y, -p.z)).multiply(was);
  }
  guess(i) { const o = this.leg.box(this.unitPieces(this.b, i)).getCenter(new T.Vector3()).sub(this.c), t = this.fw.clone().transformDirection(this.inv); if (o.length() > 2) t.addScaledVector(o.normalize(), -1); t.normalize(); const g = this.group(null, i); if (g) t.transformDirection(g.i); return [t.x, t.y, t.z]; }      // the record states no way: it is lifted off towards the eye, and the words say that no way is stated
  plan(i, out) { const r = this.or.may(this.b, i, out), seg = r.steps.map(e => { const L = e.kind === 'arrive' ? this.far(i, e.d || this.guess(i)) : e.q[0] === 'slide' ? Math.hypot(...e.q[1]) : 25; return {e, L, w: Math.max(8, L)}; }), W = seg.reduce((s, q) => s + q.w, 0); return {...r, seg, W, unit: i, dir: out}; }
  show(p, t) { let a = t * p.W; for (const s of p.seg) { const x = clamp(a / s.w, 0, 1); a -= s.w; for (const i of s.e.units) { const done = p.dir ? 1 - x : x; if (x > 0 || !this.over.has(i)) this.over.set(i, this.leg.root.matrix.clone().multiply(this.along(s.e, i, done, s.L))); } } this.place(); this.st.touch(); }
  units(p) { return [...new Set(p.seg.flatMap(s => s.e.units))]; }
  commit(p, quiet) {                                                // the plan has been carried out: write it down, shelve or unshelve
    const b = this.b, us = this.units(p); for (const s of p.seg) this.or.turn(b, s.e, p.dir); for (const i of us) this.over.delete(i); const it = this.items();
    if (p.dir && p.out) { const u = p.seg[p.seg.length - 1].e.units.slice(); if (!it.some(x => x.units.includes(u[0]))) it.unshift({units: u, box: null}); } if (!p.dir) { const i = it.findIndex(x => x.units.includes(p.unit)); if (i >= 0 && this.or.inside(b, p.unit)) it.splice(i, 1); }
    if (!quiet) { this.aim(); this.place(); this.st.touch(); this.say.changed(this); this.settle(); }
  }
  run(ms, f, end) { if (calm.matches) ms = 1; this.fly.push({t0: null, ms, f, end}); }
  tick(now) { if (!this.fly.length) return false; for (const a of [...this.fly]) { a.t0 ??= now; const t = clamp((now - a.t0) / a.ms, 0, 1); a.f(t); if (t >= 1) { this.fly.splice(this.fly.indexOf(a), 1); a.end?.(); } } this.st.touch(); return true; }
  busy() { return this.fly.length > 0; }
  low() { let low = Infinity; const m = new T.Matrix4(), b = new T.Box3(); for (const w of this.pieces('leg')) for (const t of this.leg.byKind[this.or.kindOf[w]] || []) low = Math.min(low, b.copy(t.box).applyMatrix4(m.copy(this.leg.P[w])).min.z); return low; }
  // from him into the hand, or back: the leg flies from one stand to the other and the lens goes with it
  catch(root, cam, ms = 750) { const c = this.st.cam, R1 = this.leg.root.matrix.clone(), end = {p: c.position.clone(), q: c.quaternion.clone(), f: c.fov}, a = {p: cam.position, q: cam.quaternion, f: cam.fov}; this.run(ms, t => { const x = ease(t); this.leg.root.matrix.copy(mixM(root, R1, x)); this.leg.root.matrixWorldNeedsUpdate = true; c.position.copy(a.p).lerp(end.p, x); c.quaternion.copy(a.q).slerp(end.q, x); c.fov = a.f * (end.f / a.f) ** x; c.updateProjectionMatrix(); c.updateMatrixWorld(); }, () => { this.aim(); this.place(); this.settle(); }); }
  settle() {                                                        // what is left of the leg stands on the floor on its own lowest point, and fills the picture
    if (this.b !== 'leg') return; let low = Infinity, high = -Infinity; const m = new T.Matrix4(), b = new T.Box3(); for (const w of this.pieces('leg')) for (const t of this.leg.byKind[this.or.kindOf[w]] || []) { b.copy(t.box).applyMatrix4(m.copy(this.leg.P[w])); low = Math.min(low, b.min.z); high = Math.max(high, b.max.z); }
    if (low === Infinity) return; const a = [this.lift, this.c.z, this.size.z], z = [-low, (low + high) / 2, Math.max(120, high - low)]; if (a.every((x, i) => Math.abs(x - z[i]) < .5)) return; this.run(420, t => { [this.lift, this.c.z, this.size.z] = a.map((x, i) => x + (z[i] - x) * ease(t)); this.aim(); this.place(); });
  }
  // ---- acts, the same for finger, mouse and keys
  take(i, from = 0) {
    const p = this.plan(i, true); if (!p.seg.length) { this.refuse(i, p.stop, true); return false; } const name = this.or.name(this.b, i); this.unlight();
    this.run(Math.min(900, 260 + p.W * 2.2) * (1 - from), t => this.show(p, from + (1 - from) * ease(t)), () => { if (!p.out) { this.commit(p); this.sel = i; this.refuse(i, p.stop, true, true); return; } const X = new Map([...this.over].filter(([k]) => p.seg[p.seg.length - 1].e.units.includes(k))); this.commit(p); this.toShelf(X); this.sel = i; this.say.took(this, i, p); }); return true;
  }
  toShelf(X) { const it = this.items().find(x => X.has(x.units[0])); if (!it) return; this.run(380, t => { const m = this.shelved(it, this.items().indexOf(it)); for (const [i, a] of X) this.over.set(i, mixM(a, m, ease(t))); this.place(); }, () => { for (const i of X.keys()) this.over.delete(i); this.place(); }); }
  put(i) {
    const it = this.items().find(x => x.units.includes(i)), p = this.plan(i, false); if (!p.seg.length) { if (it) { const X = new Map(it.units.map(k => [k, this.over.get(k)]).filter(q => q[1])); if (X.size) this.toShelf(X); } this.refuse(i, p.stop, false); return false; } this.unlight();
    const X = new Map(this.units(p).map(k => [k, this.over.get(k) || (it && it.units.includes(k) ? this.shelved(it, this.items().indexOf(it)) : null)]).filter(q => q[1])), end = new Map(); this.or; const first = p.seg[0]; for (const k of X.keys()) end.set(k, this.leg.root.matrix.clone().multiply(this.along(first.e, k, 0, first.L)));
    this.run(420, t => { for (const [k, a] of X) this.over.set(k, mixM(a, end.get(k), ease(t))); this.place(); }, () => this.run(Math.min(900, 260 + p.W * 2.2), t => this.show(p, ease(t)), () => { this.commit(p); this.sel = i; p.in ? this.say.set(this, i, p) : this.refuse(i, p.stop, false, true); })); return true;
  }
  next(out) { if (this.busy()) return false; const e = this.or.next(this.b, out); if (!e) return false; const i = e.units[0], L = this.or.look(this.b, i, out); if (L && L.e === e && !L.ok) { this.sel = i; this.refuse(i, L, out); return false; } if (!out) { const was = this.or.done[this.b].slice(); this.or.turn(this.b, e, false); const ok = this.or.loose(this.b); this.or.done[this.b] = was; if (!ok) { this.sel = i; const t = this.or.may(this.b, i, false); this.refuse(i, t.stop || L, false); return false; } } const r = {seg: [{e, L: e.kind === 'arrive' ? this.far(i, e.d || this.guess(i)) : 25, w: 25}], W: 25, unit: i, dir: out, out: out && e.kind === 'arrive', in: !out && this.or.chain[this.b][i].at(-1) === e.i}; this.unlight(); const it = this.items().find(x => x.units.includes(i));
    const go = () => this.run(420, t => this.show(r, ease(t)), () => { const X = new Map([...this.over].filter(([k]) => e.units.includes(k))); this.commit(r); this.sel = i; if (r.out) this.toShelf(X); r.dir ? this.say.took(this, i, r) : this.say.set(this, i, r); });
    if (!out && it) { const X = this.shelved(it, this.items().indexOf(it)), Z = new Map(e.units.map(k => [k, this.leg.root.matrix.clone().multiply(this.along(e, k, 0, r.seg[0].L))])); this.run(320, t => { for (const [k, m] of Z) this.over.set(k, mixM(X, m, ease(t))); this.place(); }, go); } else go(); return true; }
  all() { if (this.busy()) return; for (const b of this.b === 'leg' ? Object.keys(this.or.benches) : [this.b]) { this.or.all(b); this.shelf[b] = []; } this.over.clear(); this.unlight(); this.sel = null; this.scroll = 0; this.lay(); this.settle(); this.say.changed(this); this.say.none(this); }      // everything in place again at once
  leave(m) { for (const [b, u] of this.or.leave(m)) { const s = this.shelf[b] ||= []; if (!s.some(x => x.units.includes(u))) s.push({units: [u], box: null}); } this.lay(); }      // left out while it was built: everything else stands in its place
  back(pieces) { for (const p of pieces) { const [b, u] = this.or.home.get(p); this.or.done[b][u] = this.or.chain[b][u].length; const s = this.shelf[b] || [], i = s.findIndex(x => x.units.includes(u)); if (i >= 0) { s[i].units = s[i].units.filter(x => x !== u); s[i].box = null; if (!s[i].units.length) s.splice(i, 1); } } this.lay(); }
  clear(l) {                                                        // take off what stands in the way, one after the other; the first that is held itself says so
    const rest = l.filter(i => this.or.inside(this.b, i)); if (!rest.length) return; const i = rest.find(k => this.or.can(this.b, k)) ?? rest[0]; if (this.busy()) { setTimeout(() => this.clear(l), 40); return; } if (this.take(i)) setTimeout(() => this.clear(rest), 40);
  }
  refuse(i, r, out, partly = false) { if (!r) return; const l = this.or.blockers(r), free = out && l.length > 4 && r.hit.length && !r.on.length ? l.filter(u => this.or.can(this.b, u)) : [], some = free.length && free.length < l.length; this.light(some ? free : l); this.say.refused(this, i, some ? this.or.first(this.b, r, free) : this.or.say(this.b, i, r, out), l, partly); }
  light(l) { this.unlight(); this.leg.closed(false); this.lit = l.flatMap(u => this.unitPieces(this.b, u)); for (const w of this.lit) this.leg.lit(w, 1); this.leg.through(this.lit); if (l.length) { const on = new Set(this.lit); this.dim = [...this.where.keys()].filter(w => !on.has(w)); for (const w of this.dim) this.leg.lit(w, -.45); } this.st.touch(); }
  unlight() { this.leg.through([]); for (const w of [...(this.lit || []), ...(this.dim || [])]) this.leg.lit(w, 0); this.lit = this.dim = null; this.st.touch(); }
  select(i) { this.sel = i; this.unlight(); this.say.picked(this, i); }
  // ---- finger and mouse
  ray(x, y) { const s = this.st, r = new T.Raycaster(); r.setFromCamera(new T.Vector2(x / s.w * 2 - 1, 1 - y / s.h * 2), s.cam); return r.ray; }
  under(x, y, thumb) {
    for (let k = 0; k < this.items().length; k++) { const [a, b] = this.slot(k); if (Math.abs(x - a) <= this.S / 2 + 5 && Math.abs(y - b) <= this.S / 2 + 8) return this.items()[k].units[0]; }                                              // a thumb covers more than a point: if the middle finds nothing or something large, a small piece close by that can come is meant
    const h = this.leg.pick(this.ray(x, y)), i = h ? this.where.get(h.piece) : -1; if (!thumb) return i; let best = i, small = i < 0 ? 1e9 : this.wide(i); for (const r of [9, 17]) { for (let k = 0; k < 6; k++) { const q = this.leg.pick(this.ray(x + r * Math.cos(k * 1.047), y + r * Math.sin(k * 1.047))); if (!q) continue; const j = this.where.get(q.piece), w = this.wide(j); if (j !== best && w < 46 && w < small * .5 && this.or.inside(this.b, j) && this.or.can(this.b, j)) { best = j; small = w; } } if (best !== i) break; } return best;
  }
  wide(i) { const u = this.or.units(this.b)[i], b = u.box ||= this.leg.box(u.pieces); return b.getSize(new T.Vector3()).length() / this.half * this.st.h / 2; }
  onShelf(i) { return i >= 0 && !this.or.inside(this.b, i); }
  listen(el) {
    const P = new Map(); let act = null; const at = e => { const b = el.getBoundingClientRect(); return [e.clientX - b.left, e.clientY - b.top]; };
    el.addEventListener('pointerdown', e => {
      el.setPointerCapture(e.pointerId); const [x, y] = at(e); P.set(e.pointerId, {x, y}); if (this.busy()) { act = null; return; }
      if (P.size === 2) { if (act?.kind === 'pull') this.drop(act, false); const [a, b] = [...P.values()]; act = {kind: 'two', d: Math.hypot(a.x - b.x, a.y - b.y), x: (a.x + b.x) / 2, y: (a.y + b.y) / 2}; return; }
      const i = e.button === 2 ? -1 : this.under(x, y, e.pointerType === 'touch'), low = this.items().length && y > this.st.h - this.S - 26; act = {kind: low && i < 0 ? 'scroll' : i < 0 ? 'turn' : 'maybe', i, x, y, x0: x, y0: y, right: e.button === 2 || e.shiftKey, t: performance.now(), shelf: this.onShelf(i)};
    });
    el.addEventListener('pointermove', e => {
      const p = P.get(e.pointerId); if (!p) { if (e.pointerType === 'mouse' && !this.busy()) this.hover = at(e); return; } const [x, y] = at(e), dx = x - p.x, dy = y - p.y; p.x = x; p.y = y; if (!act) return;
      if (act.kind === 'two' && P.size === 2) { const [a, b] = [...P.values()], d = Math.hypot(a.x - b.x, a.y - b.y), cx = (a.x + b.x) / 2, cy = (a.y + b.y) / 2; this.zoom(d / act.d, cx, cy); this.pan(cx - act.x, cy - act.y); act.d = d; act.x = cx; act.y = cy; return; }
      const far = Math.hypot(x - act.x0, y - act.y0);
      if (act.kind === 'maybe' && far > 7) { if (act.shelf) act.kind = this.items().length * (this.S + 10) + 40 > this.st.w && Math.abs(x - act.x0) > Math.abs(y - act.y0) * 1.2 ? 'scroll' : 'carry'; else { act.kind = 'pull'; act.p = this.plan(act.i, true); this.sel = act.i; if (!act.p.seg.length) { act.kind = 'stuck'; this.refuse(act.i, act.p.stop, true); } else { this.unlight(); this.say.pulling(this, act.i); } } }
      if (act.kind === 'scroll' && act.shelf && y < this.st.h - this.S - 40) act.kind = 'carry';
      if (act.kind === 'turn') { if (act.right) this.pan(dx, dy); else this.turn(dx, dy); } else if (act.kind === 'scroll') { this.scroll = clamp(this.scroll - dx, 0, Math.max(0, this.items().length * (this.S + 10) + 40 - this.st.w)); this.place(); this.st.touch(); }
      else if (act.kind === 'pull') { act.f = clamp((far - 7) / clamp(act.p.W / this.half * this.st.h / 2, 50, 150), 0, 1); this.show(act.p, act.f); } else if (act.kind === 'stuck') { const k = 1.6 * (1 - Math.exp(-far / 40)) * Math.min(1, this.half / 200), q = this.r.clone().multiplyScalar((x - act.x0) / far * k).addScaledVector(this.u, -(y - act.y0) / far * k); this.over.set(act.i, new T.Matrix4().makeTranslation(q).multiply(this.leg.root.matrix).multiply(this.pose(act.i))); this.place(); this.st.touch(); }
      else if (act.kind === 'carry') { const it = this.items().find(q => q.units.includes(act.i)), m = this.shelved(it, this.items().indexOf(it)), g = 1 + 1.2 * clamp((act.y0 - y) / 160, 0, 1), d = 420, h = this.half / (this.room.dist * 1000) * d, a = this.st.w / this.st.h, v = this.r.clone().multiplyScalar((x - act.x0) / this.st.w * 2 * h * a).addScaledVector(this.u, -(y - act.y0) / this.st.h * 2 * h), o = new T.Vector3().setFromMatrixPosition(m); void o; const c = it.box.getCenter(new T.Vector3()).applyMatrix4(m), z = new T.Matrix4().makeTranslation(c.clone().add(v)).multiply(new T.Matrix4().makeScale(g, g, g)).multiply(new T.Matrix4().makeTranslation(c.negate())).multiply(m); for (const k of it.units) this.over.set(k, z); this.place(); this.st.touch(); }
    });
    const up = e => {
      const p = P.get(e.pointerId); P.delete(e.pointerId); if (!act || !p) return; const a = act; if (a.kind === 'two') { act = P.size ? null : null; return; } act = null; if (e.type === 'pointercancel' && a.kind !== 'turn') { this.over.clear(); this.place(); this.st.touch(); return; }
      if (a.kind === 'maybe') this.select(a.i); else if (a.kind === 'turn' && Math.hypot(p.x - a.x0, p.y - a.y0) < 6) { this.sel = null; this.unlight(); this.say.none(this); } else if (a.kind === 'pull') this.drop(a, a.f > .3); else if (a.kind === 'stuck') { this.over.delete(a.i); this.place(); this.st.touch(); } else if (a.kind === 'carry') { if (p.y < this.st.h - this.S - 40) this.put(a.i); else { const it = this.items().find(q => q.units.includes(a.i)); this.toShelf(new Map(it.units.map(k => [k, this.over.get(k)]))); } }
    };
    el.addEventListener('pointerup', up); el.addEventListener('pointercancel', up); el.addEventListener('contextmenu', e => e.preventDefault());
    el.addEventListener('wheel', e => { e.preventDefault(); const [x, y] = at(e); if (this.busy()) return; if (e.ctrlKey || Math.abs(e.deltaY) >= Math.abs(e.deltaX)) this.zoom(Math.exp(-e.deltaY * (e.ctrlKey ? .01 : .0014)), x, y); else this.turn(-e.deltaX * .5, 0); }, {passive: false});
    el.addEventListener('keydown', e => { const k = {ArrowLeft: [-24, 0], ArrowRight: [24, 0], ArrowUp: [0, -24], ArrowDown: [0, 24]}[e.key]; if (k) { this.turn(...k); e.preventDefault(); } else if (e.key === '+' || e.key === '=') this.zoom(1.2, this.st.w / 2, this.st.h / 2); else if (e.key === '-') this.zoom(1 / 1.2, this.st.w / 2, this.st.h / 2); });
  }
  drop(a, on) { if (on) { this.take(a.i, a.f); return; } const f = a.f || 0; this.run(200, t => this.show(a.p, f * (1 - ease(t))), () => { for (const i of this.units(a.p)) this.over.delete(i); this.place(); }); }
  turn(dx, dy) { const v = this.v; v.yaw += dx * .0088; v.tilt = this.b === 'leg' ? clamp(v.tilt + dy * .005, -.06, .95) : clamp(v.tilt + dy * .0088, -1.5, 1.5); this.aim(); this.place(); this.st.touch(); }
  zoom(k, x, y) { const v = this.v, s = this.st, z = clamp(v.zoom * k, .7, 40), f = 1 - v.zoom / z, a = (x / s.w * 2 - 1) * this.half * s.w / s.h, b = (1 - y / s.h * 2) * this.half, m = this.free(), mx = ((m.x + m.w / 2) / s.w * 2 - 1) * this.half * s.w / s.h, my = (1 - (m.y + m.h / 2) / s.h * 2) * this.half; v.x += (a - mx) * f; v.y += (b - my) * f; v.zoom = z; this.hem(); this.aim(); this.place(); this.st.touch(); }
  pan(dx, dy) { const v = this.v, k = 2 * this.half / this.st.h; v.x -= dx * k; v.y += dy * k; this.hem(); this.aim(); this.place(); this.st.touch(); }
  hem() { const v = this.v, w = Math.hypot(this.size.x, this.size.y) / 2, h = this.size.z / 2 + 20; if (v.zoom <= 1) { v.x = v.y = 0; } v.x = clamp(v.x, -w, w); v.y = clamp(v.y, -h, h); }
  look() { this.v.zoom = 1; this.v.x = this.v.y = 0; this.aim(); this.place(); this.st.touch(); }
}
export function mixM(a, b, t) { const p = [new T.Vector3(), new T.Quaternion(), new T.Vector3()], q = [new T.Vector3(), new T.Quaternion(), new T.Vector3()]; a.decompose(...p); b.decompose(...q); return new T.Matrix4().compose(p[0].lerp(q[0], t), p[1].slerp(q[1], t), p[2].lerp(q[2], t)); }
export {cap};
