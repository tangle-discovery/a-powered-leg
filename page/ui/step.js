// In a post the leg walks alone: one stride, computed on the man of the page (build/stride.mjs), over and over through the workshop. A touch stops it, and it lies in the hand as it was at that moment. Has the same handles as Walk (walk.js), whose place it takes there.
import * as T from 'three'; import {bent} from './joints.js'; import {mixM} from './hand.js'; import {pack} from './load.js';
const calm = matchMedia('(prefers-reduced-motion: reduce)'), rad = Math.PI / 180;
export class Walk {
  constructor(stage, leg, order) { this.st = stage; this.leg = leg; this.or = order; this.on = false; this.sound = true; this.focus = {center: new T.Vector3(), radius: 760}; this.gone = {value: 0}; this.man = {visible: false}; this.faults = []; }
  async load() { this.d ||= (await pack('stride')).stride; this.part ||= Array.from(this.or.kindOf, k => this.or.o.kinds[k].group); }
  async enter() {
    await this.load(); const j = this.st.room; this.on = true; this.right = new T.Vector3(...j.right).normalize(); this.look = new T.Vector3(j.look[0], j.look[1], 0).normalize(); this.eye = new T.Vector3(...j.eye).multiplyScalar(1000); this.D = j.dist * 1000 + 700; this.wear(); this.last = null; if (this.t === undefined) { this.t = calm.matches ? 14 / 60 : 0; this.back = 0; }
    this.turn = new T.Matrix4().makeBasis(this.right.clone().negate(), this.look.clone().negate(), new T.Vector3(0, 0, 1)); this.base = this.st.middle.clone().setZ(0).addScaledVector(this.look, 700).addScaledVector(this.right, 500); this.moved = [...Array(this.leg.n).keys()].filter(w => this.part[w] !== 'shank'); if (!this.way) this.frame_(); this.paint(0);
  }
  // the lens goes along with the middle of what is to be seen, smoothly: of the way that middle takes in one stride only the even part and the two slowest swings are kept. reach: how far the leg then still goes to either side
  frame_() {
    const n = this.d.n, C = {}, v = new T.Vector3(), E = []; for (const g of ['thigh', 'shank', 'foot']) { const b = this.leg.box([...Array(this.leg.n).keys()].filter(w => this.part[w] === g && this.leg.byKind[this.or.kindOf[w]])); C[g] = [[b.min.x, b.min.z], [b.max.x, b.min.z], [b.min.x, b.max.z], [b.max.x, b.max.z]]; }
    for (let i = 0; i < n; i++) { const h = this.at(i / this.d.fps), G = bent(this.or.o.joints, ...h.bow); let lo = Infinity, hi = -Infinity, top = 0; for (const g in C) for (const [x, z] of C[g]) { v.set(x, 0, z).applyMatrix4(G[g]).applyMatrix4(h.m); lo = Math.min(lo, v.x - h.even); hi = Math.max(hi, v.x - h.even); top = Math.max(top, v.z); } E.push([lo, hi, top]); }
    const w = [0, 1, 2].map(k => { let a = 0, b = 0; E.forEach(([l, h], i) => { const p = 2 * Math.PI * k * i / n; a += (l + h) / 2 * Math.cos(p); b += (l + h) / 2 * Math.sin(p); }); return [a / n * (k ? 2 : 1), b / n * 2]; }); this.way = u => w.reduce((s, [a, b], k) => s + a * Math.cos(2 * Math.PI * k * u) + b * Math.sin(2 * Math.PI * k * u), 0); this.reach = Math.max(...E.map(([l, h], i) => Math.max(h - this.way(i / n), this.way(i / n) - l))); this.top = Math.max(...E.map(e => e[2]));
  }
  wear() { this.leg.closed(true); this.leg.fine(true); this.leg.worn(true); }
  // where the leg is t seconds after it set out: between two pictures of the stride both are mixed
  at(t) {
    const d = this.d, x = t * d.fps, k = Math.floor(x), f = x - k, n = d.n, i = k % n, j = (k + 1) % n, A = d.M[i], B = d.M[j], on = Math.floor(k / n) * d.stride, m = (a, b) => a + (b - a) * f, p = new T.Vector3(m(A[0], B[0] + (j ? 0 : d.stride)) + on, m(A[1], B[1]), m(A[2], B[2])), q = new T.Quaternion(...A.slice(3)).slerp(new T.Quaternion(...B.slice(3)), f);
    return {m: new T.Matrix4().compose(p, q, new T.Vector3(1, 1, 1)), bow: [0, 1].map(c => m(d.bow[i][c], d.bow[j][c])), even: x / n * d.stride};
  }
  tick(now) { const dt = this.last === null ? 0 : Math.min(.05, (now - this.last) / 1000); this.last = now; if (this.paused && !this.from) return false; if (!this.paused) this.t += dt; this.paint(dt); return true; }
  paint(dt) {
    const S = this.st, h = this.at(this.t), j = this.or.o.joints, W = this.turn.clone().setPosition(this.base.clone().addScaledVector(this.right, 0)); this.bow = h.bow; this.leg.root.matrix.copy(W).multiply(h.m); const G = this.G = bent(j, ...h.bow), t = new T.Matrix4(); for (const w of this.moved) this.leg.set(w, t.multiplyMatrices(G[this.part[w]], this.leg.P[w])); this.leg.root.matrixWorldNeedsUpdate = true;
    const c = S.cam, asp = S.w / S.h, over = 58 / S.h, half = Math.max((this.top + 60) / (2 - 2 * over) / .97, this.reach / asp), x = h.even + this.way(h.even / this.d.stride), z = this.top + 30 - half * (1 - 2 * over), on = this.right.clone().multiplyScalar(-x).add(this.base), eye = on.clone().addScaledVector(this.look, -this.D).setZ(560);
    if (half * 2 * (1 - over) > this.top + 90) this.z = z + (half * 2 * (1 - over) - this.top - 90) * .45; else this.z = z;
    c.aspect = asp; c.fov = 2 * Math.atan(half / this.D) / rad; c.up.set(0, 0, 1); c.position.copy(eye); c.lookAt(on.clone().setZ(this.z)); this.focus.center.copy(on).setZ(430);
    if (this.from) { const F = this.from, u = calm.matches ? 1 : Math.min(1, F.t = (F.t || 0) + (dt || 0) / .75), k = u * u * (3 - 2 * u); c.position.lerpVectors(F.c.position, c.position.clone(), k); c.quaternion.copy(F.c.quaternion.clone().slerp(c.quaternion, k)); c.fov = F.c.fov * (c.fov / F.c.fov) ** k; this.leg.root.matrix.copy(mixM(F.r, this.leg.root.matrix, k)); if (u >= 1) this.from = null; } c.updateProjectionMatrix(); c.updateMatrixWorld(); S.touch();
  }
  release() { this.leg.worn(false); this.from = null; this.on = false; return {G: Object.fromEntries(Object.entries(this.G).map(([g, m]) => [g, m.clone()])), root: this.leg.root.matrix.clone(), cam: this.st.cam.clone(), knee: this.bow[0], ankle: this.bow[1]}; }
  resume() { this.on = true; this.paused = calm.matches; this.last = null; this.t %= this.d.n / this.d.fps; this.wear(); this.paint(0); }
  leave() { this.leg.worn(false); this.on = false; for (const w of this.moved) this.leg.set(w, this.leg.P[w]); this.leg.root.matrixWorldNeedsUpdate = true; }
  free() {} build() {}
}
