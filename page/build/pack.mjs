// Packs: a heading in JSON and blocks of numbers, squeezed, then written as a script that hands itself over. So the page works from a folder as well as from any host.
import fs from 'fs'; import {deflateRawSync, gzipSync} from 'zlib'; import {createHash} from 'crypto'; import {MeshoptEncoder as Q} from 'meshoptimizer';
export function write(dir, name, head, blocks = {}) {
  const at = {}, body = []; let off = 0; for (const [k, b] of Object.entries(blocks)) { at[k] = [off, b.length]; body.push(b); off += b.length; }
  const h = Buffer.from(JSON.stringify({...head, blocks: at})), n = Buffer.alloc(4); n.writeUInt32LE(h.length); const z = deflateRawSync(Buffer.concat([n, h, ...body]), {level: 9}), s = `__leg(${JSON.stringify(name)},"${z.toString('base64')}")\n`;
  fs.mkdirSync(dir, {recursive: true}); put(`${dir}/${name}.js`, s); return {name, bytes: s.length, wire: gzipSync(s, {level: 9}).length, v: createHash('sha256').update(s).digest('hex').slice(0, 10)};
}
const FINE = /^(carbon|paint_|plastic_|silicone|al_|pane_|rubber)/;
export function solids(kinds) {                                     // all points of a pack in one row, all triangles in another; every part knows where its own begin
  let nv = 0, ni = 0; const parts = []; for (const k of kinds) for (const p of k.parts) { parts.push([k, p]); nv += p.v.length / 3; ni += p.near.length + (p.far ? p.far.length : 0); }
  const V = new DataView(new ArrayBuffer(nv * 16)), I = new Uint32Array(ni), list = []; let v = 0, i = 0;
  for (const [k, p] of parts) {
    const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity]; for (let q = 0; q < p.v.length; q++) { lo[q % 3] = Math.min(lo[q % 3], p.v[q]); hi[q % 3] = Math.max(hi[q % 3], p.v[q]); }
    const s = Math.max(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2], 1e-3) / 65535, m = p.v.length / 3;
    for (let q = 0; q < m; q++) {
      const o = (v + q) * 16; for (let a = 0; a < 3; a++) { V.setUint16(o + 2 * a, Math.round((p.v[3 * q + a] - lo[a]) / s), true); }
      const g = [0, 1, 2].map(a => Math.max(-1, Math.min(1, p.n[3 * q + a]))), fine = FINE.test(p.mat); let low = 0; for (let a = 0; a < 3; a++) { const w = fine ? Math.round(g[a] * 2032) : 16 * Math.round(g[a] * 127), hi = Math.max(-127, Math.min(127, Math.round(w / 16))), r = Math.max(-8, Math.min(7, w - 16 * hi)); V.setInt8(o + 8 + a, hi); low |= (r & 15) << 4 * a; } V.setUint8(o + 11, low & 255); V.setUint8(o + 14, low >> 8);      // directions in steps of half a degree; for glossy finishes sixteen times finer, in the bytes that were free
      if (p.cloth) { V.setUint16(o + 6, Math.round((p.cloth[2 * q] + 900) / .03), true); V.setUint16(o + 12, Math.round((p.cloth[2 * q + 1] + 900) / .03), true); }
    }
    for (let q = 0; q < p.near.length; q++) I[i + q] = p.near[q] + v; const near = [i, p.near.length]; i += p.near.length; let far = null; if (p.far) { for (let q = 0; q < p.far.length; q++) I[i + q] = p.far[q] + v; far = [i, p.far.length]; i += p.far.length; }
    list.push({kind: k.index, mat: p.mat, ...(k.turn ? {turn: 1} : {}), lo: lo.map(x => +x.toFixed(4)), s, v: [v, m], near, far, ...(p.cloth ? {cloth: 1} : {})}); v += m;
  }
  return {head: {parts: list, points: nv, indices: ni}, blocks: {v: Buffer.from(Q.encodeGltfBuffer(new Uint8Array(V.buffer), nv, 16, 'ATTRIBUTES')), i: Buffer.from(Q.encodeGltfBuffer(new Uint8Array(I.buffer), ni, 4, 'TRIANGLES'))}};
}
export function turned(k) {                                          // is it a lathe part about its own z axis?
  let on = 0, all = 0, round = 0; for (const p of k.parts) for (let q = 0; q < p.near.length; q += 3) {
    const [a, b, c] = [0, 1, 2].map(j => p.near[q + j] * 3), v = p.v, x = [v[b] - v[a], v[b + 1] - v[a + 1], v[b + 2] - v[a + 2]], y = [v[c] - v[a], v[c + 1] - v[a + 1], v[c + 2] - v[a + 2]], n = [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]], A = Math.hypot(...n) + 1e-12, cx = (v[a] + v[b] + v[c]) / 3, cy = (v[a + 1] + v[b + 1] + v[c + 1]) / 3, w = Math.hypot(n[0], n[1]) / A;
    all += A; if (w < .2 || Math.abs(n[0] * cy - n[1] * cx) / (Math.hypot(cx, cy) + 1e-9) / A < .12) on += A; if (w > .2) round += A;
  } return on / all > .8 && round > .15 * all ? 1 : 0;
}
export function cloth(k, foot) {                                    // how the weave lies: as in v2/shoot.py lay() and weave(), measured round the part's own outline, so that a tow is as wide everywhere
  const t = k.T[0]; for (const p of k.parts) {
    if (!/^carbon(_satin)?$/.test(p.mat)) continue; const n = p.v.length / 3, W = new Float32Array(3 * n); for (let i = 0; i < n; i++) for (let a = 0; a < 3; a++) W[3 * i + a] = t[4 * a] * p.v[3 * i] + t[4 * a + 1] * p.v[3 * i + 1] + t[4 * a + 2] * p.v[3 * i + 2] + t[4 * a + 3] + (a ? 0 : 11);
    let up = 0, all = 0; for (let q = 0; q < p.near.length; q += 3) { const [a, b, c] = [0, 1, 2].map(j => p.near[q + j] * 3), e = j => [W[j] - W[a], W[j + 1] - W[a + 1], W[j + 2] - W[a + 2]], x = e(b), y = e(c), m = [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]], A = Math.hypot(...m) + 1e-12, cx = (W[a] + W[b] + W[c]) / 3, cy = (W[a + 1] + W[b + 1] + W[c + 1]) / 3; up += m[2] * (m[0] * cx + m[1] * cy) / (Math.hypot(cx, cy) + 1e-9) / A; all += A; }
    const w = up / all > .12 ? 1 : up / all < -.12 ? -1 : 0, N = 180, R = [...Array(N)].map(() => []), TAU = 2 * Math.PI, ang = i => Math.atan2(W[3 * i + 1], W[3 * i]), rad = i => Math.hypot(W[3 * i], W[3 * i + 1]);
    for (let i = 0; i < n; i++) R[Math.min(N - 1, Math.floor((ang(i) + Math.PI) / TAU * N))].push(rad(i)); let r = R.map(q => q.length ? q.sort((a, b) => a - b)[Math.floor(.8 * (q.length - 1))] : NaN);
    r = r.map((x, i) => { if (x === x) return x; let a = 1, b = 1; while (r[(i - a + N) % N] !== r[(i - a + N) % N]) a++; while (r[(i + b) % N] !== r[(i + b) % N]) b++; return (r[(i - a + N) % N] * b + r[(i + b) % N] * a) / (a + b); });
    const g = [...Array(13)].map((_, j) => Math.exp(-(((j - 6) / 2.5) ** 2))), gs = g.reduce((a, b) => a + b); r = r.map((_, i) => g.reduce((s, q, j) => s + q * r[(i + j - 6 + N) % N], 0) / gs); const L = [0]; for (let i = 0; i < N; i++) L.push(L[i] + Math.hypot(r[i], (r[(i + 1) % N] - r[(i - 1 + N) % N]) / 2 / (TAU / N)) * TAU / N); const all_ = L[N];
    const c = [], flat = i => foot && Math.abs(p.n[3 * i + 2]) > .27; for (let i = 0; i < n; i++) { const a = (ang(i) + Math.PI) / TAU * N, j = Math.min(N - 1, Math.floor(a)); c.push(flat(i) ? W[3 * i] : L[j] + (L[j + 1] - L[j]) * (a - j), flat(i) ? W[3 * i + 1] : W[3 * i + 2] - rad(i) * w); }
    const v = Array.from(p.v), nn = Array.from(p.n), extra = new Map(), mend = F => { for (let q = 0; q < F.length; q += 3) { const a = c[2 * F[q]]; for (const j of [1, 2]) { const i = F[q + j], turns = Math.round((c[2 * i] - a) / all_); if (!turns || flat(i)) continue; const key = i + ':' + turns; let m = extra.get(key); if (m === undefined) { m = v.length / 3; extra.set(key, m); v.push(v[3 * i], v[3 * i + 1], v[3 * i + 2]); nn.push(nn[3 * i], nn[3 * i + 1], nn[3 * i + 2]); c.push(c[2 * i] - turns * all_, c[2 * i + 1]); } F[q + j] = m; } } };
    mend(p.near); if (p.far) mend(p.far); p.v = Float32Array.from(v); p.n = Float32Array.from(nn); p.cloth = Float32Array.from(c, x => Math.max(-890, Math.min(1060, x)));
  }
}

function put(f, x) { const b = Buffer.from(x); if (!fs.existsSync(f) || !fs.readFileSync(f).equals(b)) fs.writeFileSync(f, b); }      // a file that has not changed is not written again
