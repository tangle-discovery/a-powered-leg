// The finishes of renders/materials.json as three.js materials, so that the page shows what the pictures show.
//   import {finishes} from './materials.mjs'
//   const F = finishes(THREE, json, {texture: path => loader.load(base + path)});   // leave `texture` out for plain colours (phones)
//   mesh.material = F.get('carbon');  F.uv(geometry, 'carbon');                     // geometry in mm, leg coordinates (z up), non-indexed or with split normals
export function finishes(T, json, {texture = null} = {}) {
  const made = new Map(), tex = new Map();
  const tile = (path) => {
    if (!tex.has(path)) { const t = texture(path); t.wrapS = t.wrapT = T.RepeatWrapping; t.colorSpace = T.NoColorSpace; tex.set(path, t); }
    return tex.get(path);
  };
  function get(name) {
    if (made.has(name)) return made.get(name);
    const f = json.finishes[name]; if (!f) throw new Error('no such finish: ' + name);
    const {color, emissive, normalMap, roughnessMap, normalScale, ...rest} = f.three, p = {...rest, name, color: new T.Color(color)};
    if (emissive) p.emissive = new T.Color(emissive);
    if (texture && normalMap) { p.normalMap = tile(normalMap); p.roughnessMap = tile(roughnessMap); p.normalScale = new T.Vector2(...normalScale); }
    const m = new T.MeshPhysicalMaterial(p); made.set(name, m); return m;
  }
  // texture coordinates in tiles, from the place of each point: 'wrap' runs round the leg's z axis, 'box' lies in the plane each face looks out of
  function uv(g, name) {
    const t = json.tiles[json.finishes[name].tile]; if (!t) return g;
    const P = g.attributes.position, N = g.attributes.normal, a = new Float32Array(P.count * 2);
    for (let i = 0; i < P.count; i++) {
      const x = P.getX(i), y = P.getY(i), z = P.getZ(i), nx = Math.abs(N.getX(i)), ny = Math.abs(N.getY(i)), nz = Math.abs(N.getZ(i));
      let u, v;
      if (t.map === 'wrap' && nz <= .72) { u = Math.atan2(y, x) * 60; v = z; }
      else if (nz >= nx && nz >= ny) { u = x; v = y; } else if (nx > ny) { u = y; v = z; } else { u = x; v = z; }
      a[2 * i] = u / t.size_mm; a[2 * i + 1] = v / t.size_mm;
    }
    g.setAttribute('uv', new T.BufferAttribute(a, 2)); return g;
  }
  return {get, uv, names: Object.keys(json.finishes)};
}
