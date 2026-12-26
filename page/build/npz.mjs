// Reads numpy's .npz without any library: a zip of .npy files.
import fs from 'fs'; import {inflateRawSync} from 'zlib';
const KIND = {i4: Int32Array, i1: Int8Array, u2: Uint16Array, f4: Float32Array, f8: Float64Array, u4: Uint32Array, u1: Uint8Array, i8: BigInt64Array, i2: Int16Array};
export function npz(file) {
  const b = fs.readFileSync(file); let e = b.length - 22; while (e >= 0 && b.readUInt32LE(e) !== 0x06054b50) e--;
  if (e < 0) throw new Error(file + ': no zip');
  const n = b.readUInt16LE(e + 10); let p = b.readUInt32LE(e + 16); const at = new Map();
  for (let i = 0; i < n; i++) {
    const how = b.readUInt16LE(p + 10), size = b.readUInt32LE(p + 20), nl = b.readUInt16LE(p + 28), xl = b.readUInt16LE(p + 30), cl = b.readUInt16LE(p + 32), off = b.readUInt32LE(p + 42);
    at.set(b.toString('utf8', p + 46, p + 46 + nl).replace(/\.npy$/, ''), {how, size, off}); p += 46 + nl + xl + cl;
  }
  return {names: [...at.keys()], has: k => at.has(k), get(k) {
    const z = at.get(k); if (!z) throw new Error(`${file}: no ${k}`);
    const s = z.off + 30 + b.readUInt16LE(z.off + 26) + b.readUInt16LE(z.off + 28); let d = b.subarray(s, s + z.size); if (z.how === 8) d = inflateRawSync(d);
    const v1 = d[6] === 1, hl = v1 ? d.readUInt16LE(8) : d.readUInt32LE(8), h = d.toString('latin1', v1 ? 10 : 12, (v1 ? 10 : 12) + hl), T = KIND[/'descr': '[<|]([a-z]\d)'/.exec(h)[1]];
    if (/'fortran_order': True/.test(h)) throw new Error(`${file} ${k}: columns first`);
    const body = d.subarray((v1 ? 10 : 12) + hl), a = new Uint8Array(body.length); a.set(body); return new T(a.buffer);
  }};
}
