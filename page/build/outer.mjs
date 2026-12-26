// Which pieces can be seen from outside on the closed leg: the leg drawn from 60 sides, 0.6 mm to a dot, counting whose dots show.
export function outer(kinds, clear, {views = 60, dot = .6, least = 6} = {}) {
  const dirs = [...Array(views)].map((_, i) => { const z = 1 - (2 * i + 1) / views, r = Math.sqrt(1 - z * z), a = i * 2.399963; return [r * Math.cos(a), r * Math.sin(a), z]; }), S = 1024 * 1.6 | 0, Z = new Float32Array(S * S), I = new Int32Array(S * S), seen = [], mid = [50, 0, 430], out = new Set(), P = [];
  kinds.forEach((k, n) => k.T.forEach((t, j) => { P.push([n, t]); seen.push(0); }));
  for (const d of dirs) {
    const u = Math.abs(d[2]) < .99 ? norm([d[1], -d[0], 0]) : [1, 0, 0], v = cross(d, u); Z.fill(-1e9); I.fill(-1);
    for (const glass of [false, true]) P.forEach(([n, t], id) => {
      const k = kinds[n]; if (clear(k) !== glass) return;
      for (const p of k.parts) {
        const f = p.far || p.near, m = p.v.length / 3, X = new Float32Array(m), Y = new Float32Array(m), D = new Float32Array(m);
        for (let i = 0; i < m; i++) { const a = p.v[3 * i], b = p.v[3 * i + 1], c = p.v[3 * i + 2], x = t[0] * a + t[1] * b + t[2] * c + t[3] - mid[0], y = t[4] * a + t[5] * b + t[6] * c + t[7] - mid[1], z = t[8] * a + t[9] * b + t[10] * c + t[11] - mid[2]; X[i] = (x * u[0] + y * u[1] + z * u[2]) / dot + S / 2; Y[i] = (x * v[0] + y * v[1] + z * v[2]) / dot + S / 2; D[i] = x * d[0] + y * d[1] + z * d[2]; }
        for (let q = 0; q < f.length; q += 3) {
          const a = f[q], b = f[q + 1], c = f[q + 2], A = (X[b] - X[a]) * (Y[c] - Y[a]) - (Y[b] - Y[a]) * (X[c] - X[a]); if (Math.abs(A) < 1e-9) continue;
          const x0 = Math.max(0, Math.ceil(Math.min(X[a], X[b], X[c]))), x1 = Math.min(S - 1, Math.floor(Math.max(X[a], X[b], X[c]))), y0 = Math.max(0, Math.ceil(Math.min(Y[a], Y[b], Y[c]))), y1 = Math.min(S - 1, Math.floor(Math.max(Y[a], Y[b], Y[c])));
          for (let y = y0; y <= y1; y++) for (let x = x0; x <= x1; x++) {
            const w1 = ((x - X[a]) * (Y[c] - Y[a]) - (y - Y[a]) * (X[c] - X[a])) / A, w2 = ((X[b] - X[a]) * (y - Y[a]) - (Y[b] - Y[a]) * (x - X[a])) / A; if (w1 < 0 || w2 < 0 || w1 + w2 > 1) continue;
            const z = D[a] + w1 * (D[b] - D[a]) + w2 * (D[c] - D[a]), o = y * S + x; if (glass) { if (z > Z[o]) seen[id]++; } else if (z > Z[o]) { Z[o] = z; I[o] = id; }
          }
        }
      }
    });
    for (const id of I) if (id >= 0) seen[id]++;
  }
  P.forEach(([n], id) => { if (seen[id] >= least) out.add(kinds[n].key); }); return out;
}
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], norm = a => { const l = Math.hypot(...a); return a.map(x => x / l); };
