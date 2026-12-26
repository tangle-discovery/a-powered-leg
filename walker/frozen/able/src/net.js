// The trained networks: two hidden layers, weights as whole numbers times a scale. act() uses + * / only, so every browser gets the same bits.
const act = x => { if (x >= 3) return 1; if (x <= -3) return -1; const s = x * x; return x * (27 + s) / (27 + 9 * s); };
export function unpack(b64) { const s = atob(b64), n = s.length >> 1, o = new Int16Array(n); for (let i = 0; i < n; i++) { o[i] = s.charCodeAt(2 * i) | s.charCodeAt(2 * i + 1) << 8; } return o; }
const cache = new WeakMap();
export function makeNet(d) {                            // d: { sizes, mean, sd, scale: [per layer], w: base64 int16 }
  let W = cache.get(d); if (!W) { const raw = unpack(d.w); W = new Float64Array(raw.length); let k = 0; for (let l = 0; l + 1 < d.sizes.length; l++) { const n = (d.sizes[l] + 1) * d.sizes[l + 1]; for (let i = 0; i < n; i++, k++) W[k] = raw[k] * d.scale[l]; } cache.set(d, W); }
  const L = d.sizes.length - 1, A = d.sizes.map(n => new Float64Array(n)), M = Float64Array.from(d.mean), S = Float64Array.from(d.sd);
  return (x, out) => { const a = A[0]; for (let i = 0; i < M.length; i++) { const z = (x[i] - M[i]) / S[i]; a[i] = z > 6 ? 6 : z < -6 ? -6 : z; }
    let k = 0; for (let l = 0; l < L; l++) { const I = d.sizes[l], O = d.sizes[l + 1], p = A[l], q = A[l + 1], b = k + I * O; for (let j = 0; j < O; j++) q[j] = W[b + j]; for (let i = 0; i < I; i++) { const c = p[i], r = k + i * O; for (let j = 0; j < O; j++) q[j] += c * W[r + j]; } if (l + 1 < L) for (let j = 0; j < O; j++) q[j] = act(q[j]); k = b + O; }
    const q = A[L]; for (let i = 0; i < q.length; i++) out[i] = q[i]; return out; };
}
