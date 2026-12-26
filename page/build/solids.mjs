// The solids of v2/mesh made light: every kind once, in two finenesses, with the error measured on the source's own points.
import fs from 'fs'; import {MeshoptSimplifier as S, MeshoptEncoder as Q} from 'meshoptimizer'; import {npz} from './npz.mjs';
export const MODS = 'socket knee kdrive adrive spring ankle foot battery boards frame covers loom'.split(' ');
export const RULE = {fine: 'half of the source mesh\'s own chord error (0.02 to 0.12 mm, by size): 0.01 to 0.06 mm; far: 0.16 to 0.24 mm', chord: d => Math.min(.12, Math.max(.02, d / 900))};

export function read(root) {                                        // lists and meshes, as they lie in the repository; anything that is missing stops the build
  const kinds = [], bad = [];
  for (const m of MODS) {
    const list = `${root}/v2/out/${m}.json`, mesh = `${root}/v2/mesh/${m}.npz`;
    for (const f of [list, mesh]) if (!fs.existsSync(f)) throw new Error('MISSING: ' + f.slice(root.length + 1));
    const z = npz(mesh);
    for (const p of JSON.parse(fs.readFileSync(list)).parts) {
      const k = {key: m + '/' + p.id, mod: m, ...p, T: p.T.map(t => t.flat())};
      if (!z.has(p.id + ':v')) { bad.push(k.key); continue; }
      const v = z.get(p.id + ':v'), n = z.get(p.id + ':n'), f = z.get(p.id + ':f'); k.V = Float32Array.from(v, x => x / 1000); k.N = n; k.F = Uint32Array.from(f); k.M = z.has(p.id + ':m') && p.mats?.length > 1 ? Uint8Array.from(z.get(p.id + ':m')) : null;
      if (!k.F.length) { bad.push(k.key); continue; }
      const lo = [1e9, 1e9, 1e9], hi = [-1e9, -1e9, -1e9]; for (let i = 0; i < k.V.length; i++) { const a = i % 3; if (k.V[i] < lo[a]) lo[a] = k.V[i]; if (k.V[i] > hi[a]) hi[a] = k.V[i]; }
      k.lo = lo; k.hi = hi; k.d = Math.hypot(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]); kinds.push(k);
    }
  }
  return {kinds, bad};
}
// The packed solids keep their surface directions in steps of half a degree, and gloss shows each step as a stair in its reflections. For glossy pieces the directions are reckoned anew from the shape, as clear() in v2/shoot.py does it:
// every corner takes the mean of the triangles that meet there, by size, but only of those that look within 25 degrees of its packed direction, so a sharp edge stays sharp
const SHINY = /^(carbon|paint_|plastic_|silicone|al_|pane_|rubber)/;
export function clear(V, N, F, turn = 25) {
  const at = new Map(), n = V.length / 3, place = new Uint32Array(n), out = new Float32Array(3 * n), lim = Math.cos(turn * Math.PI / 180); for (let i = 0; i < n; i++) { const s = `${Math.round(V[3 * i] * 1000)},${Math.round(V[3 * i + 1] * 1000)},${Math.round(V[3 * i + 2] * 1000)}`; let q = at.get(s); if (q === undefined) at.set(s, q = at.size); place[i] = q; }
  const T = F.length / 3, U = new Float64Array(3 * T), A = new Float64Array(T), of = [...Array(at.size)].map(() => []); for (let t = 0; t < T; t++) { const [a, b, c] = [3 * F[3 * t], 3 * F[3 * t + 1], 3 * F[3 * t + 2]], x = [0, 1, 2].map(k => V[b + k] - V[a + k]), y = [0, 1, 2].map(k => V[c + k] - V[a + k]), m = [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]], l = Math.hypot(...m); A[t] = l; for (let k = 0; k < 3; k++) U[3 * t + k] = m[k] / (l || 1); for (const k of new Set([place[a / 3], place[b / 3], place[c / 3]])) of[k].push(t); }
  for (let i = 0; i < n; i++) { const l = Math.hypot(N[3 * i], N[3 * i + 1], N[3 * i + 2]) || 1, d = [N[3 * i] / l, N[3 * i + 1] / l, N[3 * i + 2] / l], s = [0, 0, 0]; for (const t of of[place[i]]) if (U[3 * t] * d[0] + U[3 * t + 1] * d[1] + U[3 * t + 2] * d[2] > lim) for (let k = 0; k < 3; k++) s[k] += A[t] * U[3 * t + k]; const m = Math.hypot(...s); for (let k = 0; k < 3; k++) out[3 * i + k] = m > 1e-12 ? s[k] / m : d[k]; } return out;
}
function weld(V, N, F, near = .97) {                               // same place and nearly the same normal (14 degrees): one point with the mean normal; an edge stays an edge
  const at = new Map(), map = new Uint32Array(V.length / 3), v = [], n = [];
  for (let i = 0; i < map.length; i++) { const s = `${Math.round(V[3 * i] * 500)},${Math.round(V[3 * i + 1] * 500)},${Math.round(V[3 * i + 2] * 500)}`, x = N[3 * i], y = N[3 * i + 1], z = N[3 * i + 2], l = Math.hypot(x, y, z) || 1; let g = at.get(s), j = -1; if (!g) at.set(s, g = []); for (const q of g) { const a = n[3 * q], b = n[3 * q + 1], c = n[3 * q + 2]; if ((a * x + b * y + c * z) / l / Math.hypot(a, b, c) > near) { j = q; break; } }
    if (j < 0) { j = v.length / 3; g.push(j); v.push(V[3 * i], V[3 * i + 1], V[3 * i + 2]); n.push(0, 0, 0); } n[3 * j] += x / l; n[3 * j + 1] += y / l; n[3 * j + 2] += z / l; map[i] = j; }
  for (let j = 0; j < n.length; j += 3) { const l = Math.hypot(n[j], n[j + 1], n[j + 2]) || 1; n[j] /= l; n[j + 1] /= l; n[j + 2] /= l; }
  const f = []; for (let t = 0; t < F.length; t += 3) { const a = map[F[t]], b = map[F[t + 1]], c = map[F[t + 2]]; if (a !== b && b !== c && a !== c) f.push(a, b, c); }
  return {v: Float32Array.from(v), n: Float32Array.from(n), f: Uint32Array.from(f)};
}
const simple = (m, f, err, edge) => S.simplifyWithAttributes(f, m.v, 3, m.n, 3, [err * 1.2, err * 1.2, err * 1.2], null, 0, err, edge ? ['ErrorAbsolute', 'LockBorder'] : ['ErrorAbsolute'])[0];
function compact(m, f) {                                            // only the points that are used, in the order the card likes
  const [map, n] = Q.reorderMesh(f, true, true), v = new Float32Array(3 * n), k = new Float32Array(3 * n);
  for (let i = 0; i < map.length; i++) if (map[i] !== 0xffffffff) for (let a = 0; a < 3; a++) { v[3 * map[i] + a] = m.v[3 * i + a]; k[3 * map[i] + a] = m.n[3 * i + a]; }
  return {v, n: k, f};
}
export function miss(src, m, most = 1500) {                         // distance of the source's points from the light mesh, mm: the largest and the 99th of 100
  const T = m.f.length / 3; if (!T) return [NaN, NaN]; const lo = [1e9, 1e9, 1e9], hi = [-1e9, -1e9, -1e9]; for (let i = 0; i < m.v.length; i++) { lo[i % 3] = Math.min(lo[i % 3], m.v[i]); hi[i % 3] = Math.max(hi[i % 3], m.v[i]); }
  const cell = Math.max(.05, Math.cbrt((hi[0] - lo[0] + .1) * (hi[1] - lo[1] + .1) * (hi[2] - lo[2] + .1) / Math.max(64, T / 4))), D = [0, 1, 2].map(a => Math.max(1, Math.ceil((hi[a] - lo[a]) / cell + 1e-6))), G = new Map(), c = (x, a) => Math.min(D[a] - 1, Math.max(0, Math.floor((x - lo[a]) / cell)));
  for (let t = 0; t < T; t++) { const p = [0, 1, 2].map(k => m.f[3 * t + k] * 3), l = [0, 1, 2].map(a => c(Math.min(...p.map(q => m.v[q + a])), a)), h = [0, 1, 2].map(a => c(Math.max(...p.map(q => m.v[q + a])), a)); for (let x = l[0]; x <= h[0]; x++) for (let y = l[1]; y <= h[1]; y++) for (let z = l[2]; z <= h[2]; z++) { const g = (x * D[1] + y) * D[2] + z; (G.get(g) || G.set(g, []).get(g)).push(t); } }
  const out = [], n = src.v.length / 3, st = Math.max(1, Math.floor(n / most));
  for (let i = 0; i < n; i += st) {
    const P = [src.v[3 * i], src.v[3 * i + 1], src.v[3 * i + 2]], C = P.map((x, a) => c(x, a)); let best = Infinity;
    for (let r = 0; r <= Math.max(...D); r++) {
      for (let x = Math.max(0, C[0] - r); x <= Math.min(D[0] - 1, C[0] + r); x++) for (let y = Math.max(0, C[1] - r); y <= Math.min(D[1] - 1, C[1] + r); y++) for (let z = Math.max(0, C[2] - r); z <= Math.min(D[2] - 1, C[2] + r); z++) if (Math.max(Math.abs(x - C[0]), Math.abs(y - C[1]), Math.abs(z - C[2])) === r) for (const t of G.get((x * D[1] + y) * D[2] + z) || []) best = Math.min(best, toTri(P, m.v, m.f[3 * t] * 3, m.f[3 * t + 1] * 3, m.f[3 * t + 2] * 3));
      if (best <= r * cell * r * cell) break;
    }
    out.push(Math.sqrt(best));
  }
  out.sort((a, b) => a - b); return [out[out.length - 1], out[Math.floor(out.length * .99)]];
}
function toTri(p, v, a, b, c) {                                     // squared distance of a point from a triangle (Ericson)
  const s = (i, j) => [v[i] - v[j], v[i + 1] - v[j + 1], v[i + 2] - v[j + 2]], dot = (x, y) => x[0] * y[0] + x[1] * y[1] + x[2] * y[2], ab = s(b, a), ac = s(c, a), f = q => [p[0] - v[q], p[1] - v[q + 1], p[2] - v[q + 2]], ap = f(a), d1 = dot(ab, ap), d2 = dot(ac, ap), len = x => dot(x, x), bp = f(b), d3 = dot(ab, bp), d4 = dot(ac, bp), cp = f(c), d5 = dot(ab, cp), d6 = dot(ac, cp), on = (u, w) => len([ap[0] - u * ab[0] - w * ac[0], ap[1] - u * ab[1] - w * ac[1], ap[2] - u * ab[2] - w * ac[2]]);
  if (d1 <= 0 && d2 <= 0) return len(ap); if (d3 >= 0 && d4 <= d3) return len(bp); const vc = d1 * d4 - d3 * d2; if (vc <= 0 && d1 >= 0 && d3 <= 0) return on(d1 / (d1 - d3), 0); if (d6 >= 0 && d5 <= d6) return len(cp); const vb = d5 * d2 - d1 * d6; if (vb <= 0 && d2 >= 0 && d6 <= 0) return on(0, d2 / (d2 - d6));
  const va = d3 * d6 - d5 * d4; if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) { const w = (d4 - d3) / (d4 - d3 + d5 - d6); return on(1 - w, w); } const q = 1 / (va + vb + vc); return on(vb * q, vc * q);
}
export async function light(kinds, measure = true) {       // -> k.parts: one for every finish on the piece: {mat, v, n, near, far}
  await S.ready; await Q.ready; S.useExperimentalFeatures = true;
  for (const k of kinds) {
    const c = RULE.chord(k.d), e = c * .5, shiny = k.V.length > 1800 && (k.mats || [k.mat]).some(q => SHINY.test(q)); if (shiny) k.N = clear(k.V, k.N, k.F); k.err = e; k.src = k.F.length / 3; k.parts = []; k.miss = [0, 0];
    for (let q = 0; q < (k.M ? k.mats.length : 1); q++) {
      let F = k.F; if (k.M) { const g = []; for (let t = 0; t < k.M.length; t++) if (Math.min(k.M[t], k.mats.length - 1) === q) g.push(F[3 * t], F[3 * t + 1], F[3 * t + 2]); F = Uint32Array.from(g); } if (!F.length) continue;
      const w = weld(k.V, k.N, F); let f = simple(w, w.f, e, !!k.M); if (!f.length) f = w.f; const near = compact(w, Uint32Array.from(f)); let far = simple(near, near.f, Math.max(.16, 2 * c), !!k.M); if (!far.length || far.length > .8 * near.f.length) far = null;
      if (measure) { const d = miss(compact(w, w.f.slice()), near); k.miss = [Math.max(k.miss[0], d[0]), Math.max(k.miss[1], d[1])]; }
      k.parts.push({mat: k.mats ? k.mats[q] : k.mat, v: near.v, n: near.n, near: near.f, far: far && Uint32Array.from(far)});
    }
    k.tri = k.parts.reduce((s, p) => s + p.near.length / 3, 0); k.trifar = k.parts.reduce((s, p) => s + (p.far || p.near).length / 3, 0); k.V = k.N = k.F = k.M = null;
  }
}
// the first sight of the leg: half a millimetre may be missing, the smallest pieces and what lies behind the windows are left out; it stands there until the real skin has come
const BEHIND = k => ['boards', 'battery', 'loom'].includes(k.mod) || /air_duct|duct_foam/.test(k.key);
export function first(kinds, err = .5, least = 4) { return kinds.filter(k => k.d > least && !BEHIND(k)).map(k => ({...k, parts: k.parts.map(p => { const m = {v: p.v, n: p.n}, f = S.simplifyWithAttributes(p.near, p.v, 3, p.n, 3, [err * .5, err * .5, err * .5], null, 0, err, ['ErrorAbsolute', 'Prune'])[0], c = f.length ? compact(m, Uint32Array.from(f)) : null; return c && {mat: p.mat, v: c.v, n: c.n, near: c.f, far: null}; }).filter(Boolean)})).filter(k => k.parts.length); }
