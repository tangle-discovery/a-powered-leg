// All pieces in three.js: every kind once on the card, every piece a place of its own. Also: which piece lies under a finger.
import * as T from 'three'; import {MeshoptDecoder} from 'meshoptimizer/decoder';
export class Leg {
  constructor(stage, F, order, places) {
    this.st = stage; this.order = order; this.o = order.o; const n = this.n = this.o.pieces; this.P = [...Array(n)].map((_, i) => { const p = places.subarray(12 * i, 12 * i + 12); return new T.Matrix4().set(p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], p[9], p[10], p[11], 0, 0, 0, 1); });
    this.root = new T.Group(); this.root.matrixAutoUpdate = false; stage.scene.add(this.root); this.fin = stage.finishes(F); this.inst = [...Array(n)].map(() => []); this.byKind = this.o.kinds.map(() => null); this.shown = new Uint8Array(n); this.M = this.P.map(m => m.clone()); this.glow = new Float32Array(n); this.batches = []; this.have = new Set(); this.sph = [];
    this.bySolid = new Map(this.o.kinds.map((k, i) => [k.solid, i]));
  }
  async add(name, pack) {                                           // a pack of solids goes onto the card: one batch of solid finishes, one of clear ones
    if (this.have.has(name)) return; this.have.add(name); await MeshoptDecoder.ready; const early = name === 'first'; if (early && this.have.has('skin')) return; if (name === 'skin') this.forget();
    const v = new Uint8Array(pack.points * 16), i = new Uint32Array(pack.indices); MeshoptDecoder.decodeGltfBuffer(v, pack.points, 16, pack.blocks.v, 'ATTRIBUTES'); MeshoptDecoder.decodeGltfBuffer(new Uint8Array(i.buffer), pack.indices, 4, pack.blocks.i, 'TRIANGLES'); const D = new DataView(v.buffer), white = new T.Color(1, 1, 1);
    const geo = (p, [i0, n]) => {                                   // near or far: only the points it uses itself
      const v0 = p.v[0], map = new Int32Array(p.v[1]).fill(-1), idx = new Uint32Array(n); let m = 0; for (let q = 0; q < n; q++) { const a = i[i0 + q] - v0; if (map[a] < 0) map[a] = m++; idx[q] = map[a]; }
      const pos = new Float32Array(3 * m), nor = new Int16Array(4 * m), fin = new Uint8Array(4 * m), cl = new Uint16Array(2 * m), f = this.fin.index[p.mat]; if (f === undefined) throw new Error('no finish ' + p.mat);
      for (let a = 0; a < map.length; a++) { const q = map[a]; if (q < 0) continue; const o = (v0 + a) * 16; for (let c = 0; c < 3; c++) { pos[3 * q + c] = p.lo[c] + D.getUint16(o + 2 * c, true) * p.s; const r = c === 0 ? D.getUint8(o + 11) & 15 : c === 1 ? D.getUint8(o + 11) >> 4 : D.getUint8(o + 14) & 15; nor[4 * q + c] = (D.getInt8(o + 8 + c) * 16 + (r > 7 ? r - 16 : r)) * 16; } cl[2 * q] = D.getUint16(o + 6, true); cl[2 * q + 1] = D.getUint16(o + 12, true); fin[4 * q] = f; fin[4 * q + 1] = p.turn || 0; }
      const g = new T.BufferGeometry(); g.setAttribute('position', new T.BufferAttribute(pos, 3)); g.setAttribute('normal', new T.BufferAttribute(nor, 4, true)); g.setAttribute('fin', new T.BufferAttribute(fin, 4)); g.setAttribute('cloth', new T.BufferAttribute(cl, 2)); g.setIndex(new T.BufferAttribute(idx, 1)); g.computeBoundingSphere(); g.computeBoundingBox(); g.m = m; return g;
    };
    for (const clear of [false, true]) {
      const L = pack.parts.filter(p => this.fin.isClear(p.mat) === clear); if (!L.length) continue; const G = L.map(p => [geo(p, p.near), p.far ? geo(p, p.far) : null]), sum = f => G.flat().reduce((s, g) => s + (g ? f(g) : 0), 0), B = new T.BatchedMesh(L.reduce((s, p) => s + this.kind(p).n, 0), sum(g => g.m), sum(g => g.index.count), clear ? this.fin.clear : this.fin.solid); B.frustumCulled = false; B.perObjectFrustumCulled = !this.whole; B.sortObjects = clear; B.matrixAutoUpdate = false; B.renderOrder = clear ? 5 : 0;
      L.forEach((p, q) => {
        const [near, far] = G[q], a0 = B.addGeometry(near), a1 = far ? B.addGeometry(far) : a0, g = far || near, k = this.kindIndex(p), K = this.o.kinds[k]; (this.byKind[k] ||= []).push({pos: g.attributes.position.array, idx: g.index.array, box: near.boundingBox, c: near.boundingSphere.center.clone(), r: near.boundingSphere.radius});
        for (let j = 0; j < K.n; j++) { const w = this.o.first[k] + j, a = B.addInstance(this.fineNow ? a0 : a1); B.setColorAt(a, white); B.setMatrixAt(a, this.M[w]); B.setVisibleAt(a, !!this.shown[w]); this.inst[w].push([B, a, a0, a1]); if (this.glow[w]) this.lit(w, this.glow[w]); }
      });
      this.root.add(B); this.batches.push(B); B.inner = name.startsWith('in_'); if (B.inner) B.visible = !this.shut; if (early) (this.early ||= []).push(B);
    }
    this.st.touch();
  }
  through(list) {                                                   // what holds a piece shines through whatever lies in front of it
    if (!this.ghost) { this.ghost = new T.Group(); this.root.add(this.ghost); (this.st.unshadowed ||= []).push(this.ghost); this.ghostMat = new T.ShaderMaterial({transparent: true, depthTest: false, depthWrite: false, blending: T.AdditiveBlending, uniforms: {uAccent: this.st.u.uAccent}, vertexShader: 'varying vec3 n, v; void main() { vec4 p = modelViewMatrix * vec4(position, 1.); n = normalMatrix * normal; v = -p.xyz; gl_Position = projectionMatrix * p; }', fragmentShader: 'uniform vec3 uAccent; varying vec3 n, v; void main() { float f = 1. - abs(dot(normalize(n), normalize(v))); gl_FragColor = vec4(uAccent * (.10 + .5 * f * f), 1.); }'}); this.ghostGeo = new Map(); }
    this.ghost.clear(); for (const w of list.slice(0, 300)) for (const t of this.byKind[this.order.kindOf[w]] || []) { let g = this.ghostGeo.get(t); if (!g) { g = new T.BufferGeometry(); g.setAttribute('position', new T.BufferAttribute(t.pos, 3)); g.setIndex(new T.BufferAttribute(t.idx, 1)); g.computeVertexNormals(); this.ghostGeo.set(t, g); } const m = new T.Mesh(g, this.ghostMat); m.matrixAutoUpdate = false; m.matrix.copy(this.M[w]); m.renderOrder = 9; this.ghost.add(m); }
  }
  bend(G, part) { this.straight ||= this.P; this.P = G ? this.straight.map((m, w) => new T.Matrix4().multiplyMatrices(G[part[w]], m)) : this.straight; }      // where every piece is at home: straight as in the records, or as he bore it when he was stopped
  closed(on) { if (this.shut === on) return; this.shut = on; for (const B of this.batches) if (B.inner) B.visible = !on; if (!on && this.stale) { this.stale = false; this.inst.forEach((l, w) => { for (const [B, a] of l) if (B.inner) B.setMatrixAt(a, this.M[w]); }); } }      // what nobody can see on the closed leg is not drawn
  forget() { if (!this.early) return; const E = new Set(this.early); this.early = null; this.inst = this.inst.map(l => l.filter(q => !E.has(q[0]))); this.byKind = this.byKind.map(() => null); for (const B of E) { this.root.remove(B); this.batches.splice(this.batches.indexOf(B), 1); const u = this.st.unshadowed, i = u ? u.indexOf(B) : -1; if (i >= 0) u.splice(i, 1); B.dispose(); } }      // the first sight has done its work
  // on him the whole leg is in the picture: nobody asks for every piece in every picture whether it can be seen
  worn(on) { this.whole = on; for (const B of this.batches) { B.perObjectFrustumCulled = !on; B._visibilityChanged = true; } }
  fine(on) { if (this.fineNow === on) return; this.fineNow = on; for (const l of this.inst) for (const [B, a, near, far] of l) if (near !== far) B.setGeometryIdAt(a, on ? near : far); for (const B of this.batches) B._visibilityChanged = true; }      // near or far solids for everything at once
  kindIndex(p) { return this.bySolid.get(p.kind); }
  kind(p) { return this.o.kinds[this.kindIndex(p)]; }
  set(w, m) { this.M[w].copy(m); for (const [B, a] of this.inst[w]) if (B.inner && this.shut) this.stale = true; else B.setMatrixAt(a, m); }      // what is hidden learns its place when it is shown again
  show(w, on) { if (this.shown[w] === +on) return; this.shown[w] = +on; for (const [B, a] of this.inst[w]) B.setVisibleAt(a, on); }
  lit(w, g) { this.glow[w] = g; const c = new T.Color(1 + g, 1, 1); for (const [B, a] of this.inst[w]) B.setColorAt(a, c); }
  box(pieces, out = new T.Box3()) { out.makeEmpty(); const b = new T.Box3(); for (const w of pieces) for (const t of this.byKind[this.order.kindOf[w]] || []) out.union(b.copy(t.box).applyMatrix4(this.P[w])); return out; }
  pick(ray, max = Infinity) {                                       // the first piece on the ray, in world millimetres; clear panes are touched like all others
    const inv = new T.Matrix4(), m = new T.Matrix4(), r = new T.Ray(), c = new T.Vector3(), a = new T.Vector3(), b = new T.Vector3(), d = new T.Vector3(), hit = new T.Vector3(); let best = max, who = -1; const list = [];
    for (let w = 0; w < this.n; w++) { if (!this.shown[w]) continue; const K = this.byKind[this.order.kindOf[w]]; if (!K) continue; m.multiplyMatrices(this.root.matrix, this.M[w]); const s = m.getMaxScaleOnAxis(); for (const t of K) { c.copy(t.c).applyMatrix4(m); if (ray.distanceSqToPoint(c) > (t.r * s) ** 2) continue; const near = c.sub(ray.origin).dot(ray.direction) - t.r * s; list.push([near, w, t, s]); } }
    list.sort((x, y) => x[0] - y[0]);
    for (const [near, w, t, s] of list) { if (near > best) break; m.multiplyMatrices(this.root.matrix, this.M[w]); r.copy(ray).applyMatrix4(inv.copy(m).invert()); if (!r.intersectsBox(t.box)) continue; const p = t.pos, i = t.idx; for (let q = 0; q < i.length; q += 3) { a.fromArray(p, 3 * i[q]); b.fromArray(p, 3 * i[q + 1]); d.fromArray(p, 3 * i[q + 2]); if (r.intersectTriangle(a, b, d, false, hit)) { const l = c.copy(hit).applyMatrix4(m).sub(ray.origin).length(); if (l < best) { best = l; who = w; } } } }
    return who < 0 ? null : {piece: who, dist: best};
  }
}
