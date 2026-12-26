// The place where the leg stands: the workshop of the pictures, its light, the lens and the film. While somebody moves something, one picture at a time; as soon as all is still, every new picture takes the light from another part of the room and is added to the last, so shadows and edges come out as soft and sharp as in the renderings.
import * as T from 'three'; import {pieceV, pieceF, roomV, roomF, quadV, addF, filmF, PATTERN} from './shade.js';
const V3 = (a, k = 1) => new T.Vector3(...a).multiplyScalar(k), MM = 1000;
export class Stage {
  static async make(canvas, pack) { const s = new Stage(); await s.init(canvas, pack); return s; }
  async init(canvas, pack) {
    const R = this.r = new T.WebGLRenderer({canvas, antialias: false, alpha: false, powerPreference: 'high-performance', stencil: false, depth: false}); R.autoClear = false; R.outputColorSpace = T.LinearSRGBColorSpace; R.toneMapping = T.NoToneMapping; R.info.autoReset = false;
    this.room = pack.room; this.scene = new T.Scene(); this.cam = new T.PerspectiveCamera(20, 1, 60, 9000); this.cam.up.set(0, 0, 1); this.lampCam = new T.OrthographicCamera(-1, 1, 1, -1, 1, 4000); this.middle = V3(this.room.middle, MM);
    this.light(pack); this.shadowSize(2048); this.still = 0; this.want = 96; this.dirty = true;
    this.quad = new T.Mesh(new T.PlaneGeometry(2, 2)); this.quad.frustumCulled = false; this.flat = new T.Scene(); this.flat.add(this.quad); this.fcam = new T.OrthographicCamera(-1, 1, 1, -1, 0, 1);
    await this.workshop(pack);
    const M = (f, u, x = {}) => new T.ShaderMaterial({vertexShader: quadV, fragmentShader: f, uniforms: u, depthTest: false, depthWrite: false, ...x}); this.add = M(addF, {uT: {value: null}}, {blending: T.CustomBlending, blendSrc: T.OneFactor, blendDst: T.OneFactor, blendEquation: T.AddEquation, transparent: true});
    const n = this.room.film, L = new T.Data3DTexture(padded(this.filmBytes, n), n, n, n); L.minFilter = L.magFilter = T.LinearFilter; L.needsUpdate = true; this.film = M(filmF, {uT: {value: null}, uA: {value: null}, uMix: {value: 1}, uDepth: {value: null}, uFilm: {value: L}, uN: {value: 1}, uAO: {value: 1}, uNear: {value: 1}, uFar: {value: 1}, uTanY: {value: 1}, uAspect: {value: 1}, uPx: {value: new T.Vector2()}, uGrain: {value: 0}});
    this.depthMat = new T.MeshDepthMaterial({side: T.DoubleSide}); this.depthMat.colorWrite = false; this.scale = Math.min(devicePixelRatio || 1, 2.5); this.move = 1; this.most = 1.1e6; this.slow = []; this.size(canvas.clientWidth, canvas.clientHeight);
  }
  // ---- light
  light(pack) {
    const [w, h] = this.room.light, b = pack.blocks.light, f = new Uint16Array(b.buffer.slice(b.byteOffset, b.byteOffset + w * h * 8)); this.filmBytes = b.subarray(w * h * 8);
    const flip = new Uint16Array(f.length); for (let y = 0; y < h; y++) flip.set(f.subarray(y * w * 4, (y + 1) * w * 4), (h - 1 - y) * w * 4); const t = new T.DataTexture(flip, w, h, T.RGBAFormat, T.HalfFloatType); t.mapping = T.EquirectangularReflectionMapping; t.minFilter = t.magFilter = T.LinearFilter; t.needsUpdate = true;
    const P = new T.PMREMGenerator(this.r), rt = P.fromEquirectangular(t); P.dispose(); const H = rt.height, mip = Math.log2(H) - 2; this.envDefs = {CUBEUV_TEXEL_WIDTH: 1 / (3 * Math.max(2 ** mip, 112)), CUBEUV_TEXEL_HEIGHT: 1 / H, CUBEUV_MAX_MIP: mip.toFixed(1)};
    // the same light as numbers: soft light all round (without the big lamp, which throws the shadow while things move), and a list of places to take it from
    const F = T.DataUtils.fromHalfFloat, dir = (x, y) => { const p = (x + .5) / w * 2 * Math.PI - Math.PI, q = Math.PI / 2 - (y + .5) / h * Math.PI; return [Math.cos(q) * Math.sin(p), Math.cos(q) * Math.cos(p), Math.sin(q)]; };      // the middle of the picture looks along +y
    const key = V3(this.room.key, MM).sub(this.middle).normalize(), sh = [...Array(9)].map(() => [0, 0, 0]), E = [0, 0, 0], A = [0, 0, 0], c = new Float64Array(w * h); let sum = 0;
    const K = [3.141593, 2.094395, 2.094395, 2.094395, .785398, .785398, .785398, .785398, .785398], N = [.282095, .488603, .488603, .488603, 1.092548, 1.092548, .315392, 1.092548, .546274];
    for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) {
      const i = y * w + x, d = dir(x, y), dw = 2 * Math.PI / w * Math.PI / h * Math.hypot(d[0], d[1]), L = [F(f[4 * i]), F(f[4 * i + 1]), F(f[4 * i + 2])], lum = (.2 * L[0] + .7 * L[1] + .1 * L[2]) * dw; sum += lum; c[i] = sum;
      if (lum / dw > 3 && d[0] * key.x + d[1] * key.y + d[2] * key.z > .6) { for (let a = 0; a < 3; a++) { E[a] += L[a] * dw; A[a] += d[a] * lum; } continue; }
      const [X, Y, Z] = d, B = [1, Y, Z, X, X * Y, Y * Z, 3 * Z * Z - 1, X * Z, X * X - Y * Y]; for (let j = 0; j < 9; j++) for (let a = 0; a < 3; a++) sh[j][a] += L[a] * dw * B[j] * N[j] * N[j] * K[j];
    }
    this.key = {dir: V3(A).normalize(), E: V3(E)}; this.places = {w, h, c, sum, dir, L: i => [F(f[4 * i]), F(f[4 * i + 1]), F(f[4 * i + 2])]};
    this.u = {uEnv: {value: rt.texture}, uSH: {value: sh.map(q => V3(q))}, uAmb: {value: 1}, uStill: {value: 0}, uL: {value: this.key.dir.clone()}, uE: {value: this.key.E.clone()}, uShadow: {value: null}, uShadowM: {value: new T.Matrix4()}, uShadowPx: {value: new T.Vector2()}, uTime: {value: 0}, uDot: {value: 1}, uCut: {value: new T.Vector4(0, 0, 0, 0)}, uAccent: {value: V3(pack.finishes.paint_orange.linear)}};
  }
  finishes(F) {                                                     // the table of finishes, one row for each
    const names = Object.keys(F), W = 5, d = new Float32Array(names.length * W * 4);
    names.forEach((n, i) => { const f = F[n], [lo, hi] = f.rough; let pat = PATTERN[{grain: 'grain', machined: 'machined', twill: 'twill', plies: 'plies', weave: 'weave'}[f.tile] || 'none'], k = 1; if (n === 'steel_ground') pat = PATTERN.ground; if (n === 'pcb') pat = PATTERN.pcb; if (n === 'paint_titan') pat = PATTERN.paint; if (n === 'laminations') k = .35; if (n === 'carbon_edge') k = .28; if (/silicone|heatshrink|cable/.test(n)) pat = PATTERN.soft; const em = f.emission ? f.emission[0].map(x => x * f.emission[1]) : [0, 0, 0];
      d.set([...f.linear, f.metal, lo, hi, f.coat ? f.coat[0] : 0, f.coat ? Math.max(.045, f.coat[1]) : .1, f.ior || 1.5, f.coat_ior || 1.5, pat, k, ...em, f.sheen ? f.sheen[0] : 0, f.transmission || 0, 0, 0, 0], i * W * 4); });
    const t = new T.DataTexture(d, W, names.length, T.RGBAFormat, T.FloatType); t.needsUpdate = true; const make = (clear, cut) => new T.ShaderMaterial({vertexShader: pieceV, fragmentShader: pieceF, defines: {...this.envDefs, ...(cut ? {CUT: 1} : {})}, uniforms: {...this.u, uFin: {value: t}, uClear: {value: clear ? 1 : 0}}, side: clear ? T.FrontSide : T.DoubleSide, ...(clear ? {transparent: true, depthWrite: false, blending: T.CustomBlending, blendSrc: T.OneFactor, blendDst: T.OneMinusSrcAlphaFactor} : {})});
    return {index: Object.fromEntries(names.map((n, i) => [n, i])), solid: make(false), cut: make(false, true), clear: make(true), isClear: n => (F[n].transmission || 0) > .5};
  }
  shadowSize(n) { this.shadow?.dispose(); const t = new T.DepthTexture(n, n, T.UnsignedIntType); t.compareFunction = T.LessEqualCompare; t.minFilter = t.magFilter = T.LinearFilter; this.shadow = new T.WebGLRenderTarget(n, n, {depthTexture: t}); this.u.uShadow.value = t; }
  // ---- workshop
  async workshop(pack) {
    const j = this.room, im = await createImageBitmap(new Blob([pack.blocks.plate], {type: 'image/jpeg'}), {imageOrientation: 'flipY'}), t = new T.Texture(im); t.flipY = false; t.colorSpace = T.SRGBColorSpace; t.minFilter = T.LinearMipmapLinearFilter; t.anisotropy = 4; t.needsUpdate = true;
    this.ru = {...this.u, uPlate: {value: t}, uEye: {value: V3(j.eye, MM)}, uRight: {value: V3(j.right)}, uUp: {value: V3(j.up)}, uLook: {value: V3(j.look)}, uTan: {value: new T.Vector2(...j.tan)}, uSoft: {value: .42}, uMean: {value: 0}, uBlur: {value: 0}}; const mat = f => new T.ShaderMaterial({vertexShader: roomV, fragmentShader: roomF, defines: {...this.envDefs}, uniforms: {...this.ru, uFloor: {value: f}}, side: T.DoubleSide});
    const g = new T.Group(); g.rotation.z = j.az + Math.PI / 2; const floor = new T.Mesh(new T.PlaneGeometry(44000, 14000), mat(1)); floor.position.set(0, -3800, 0); const wall = new T.Mesh(new T.PlaneGeometry(44000, 9000), mat(0)); wall.rotation.x = Math.PI / 2; wall.position.set(0, j.wall * MM, 4400); g.add(floor, wall); this.scene.add(g); this.roomGroup = g; for (const o of [floor, wall]) o.renderOrder = -1;
  }
  size(w, h) {
    this.w = w; this.h = h; const mk = (s, k) => { const W = Math.max(2, Math.round(w * s)), H = Math.max(2, Math.round(h * s)); return new T.WebGLRenderTarget(W, H, {type: T.HalfFloatType, samples: k, depthTexture: new T.DepthTexture(W, H, T.UnsignedIntType), minFilter: T.LinearFilter, magFilter: T.LinearFilter}); }; for (const q of [this.a, this.b, this.sum]) q?.dispose(); this.r.setPixelRatio(1); this.r.setSize(Math.round(w * this.scale), Math.round(h * this.scale), false);
    this.a = mk(this.scale * Math.min(1, Math.sqrt(this.most / (w * h * this.scale * this.scale))) * this.move, 4); this.b = mk(this.scale, 0); this.sum = new T.WebGLRenderTarget(this.b.width, this.b.height, {type: this.r.extensions.has('EXT_float_blend') ? T.FloatType : T.HalfFloatType, depthBuffer: false, minFilter: T.NearestFilter, magFilter: T.NearestFilter}); this.touch();
  }
  mmPerDot() { const c = this.cam; return 2 * Math.tan(c.fov * Math.PI / 360) * this.room.dist * MM / (this.h * this.scale); }
  load() {                                                          // what the card holds and draws, for the test to hold against its limits
    const px = t => t.width * t.height, geo = this.scene.children.flatMap(o => o.children).filter(o => o.isBatchedMesh).reduce((b, m) => b + [...Object.values(m.geometry.attributes), m.geometry.index].reduce((q, a) => q + a.array.byteLength, 0), 0), im = this.ru.uPlate.value.image, env = this.u.uEnv.value.image;
    return {MB: {moving: px(this.a) * (4 * 12 + 12) / 1e6, still: px(this.b) * 12 / 1e6 + px(this.sum) * 16 / 1e6, shadow: px(this.shadow) * 4 / 1e6, room: im.width * im.height * 4 * 1.34 / 1e6 + env.width * env.height * 8 / 1e6, solids: geo / 1e6}, triangles: this.r.info.render.triangles, calls: this.r.info.render.calls};
  }
  touch() { this.dirty = true; this.still = 0; }
  aim(L, center, radius) {                                          // the lamp's own view: as narrow as what is looked at, as deep as everything
    const c = this.lampCam; c.up.set(Math.abs(L.z) > .95 ? 1 : 0, 0, Math.abs(L.z) > .95 ? 0 : 1); c.left = c.bottom = -radius; c.right = c.top = radius; c.near = 10; c.far = 9000; c.position.copy(center).addScaledVector(L, 1800); c.lookAt(center); c.updateProjectionMatrix(); c.updateMatrixWorld(); const B = new T.Matrix4().set(.5, 0, 0, .5, 0, .5, 0, .5, 0, 0, .5, .5, 0, 0, 0, 1); this.u.uShadowM.value.copy(B).multiply(c.projectionMatrix).multiply(c.matrixWorldInverse); this.u.uShadowPx.value.set(1 / this.shadow.width, 2 * radius / this.shadow.width);
  }
  shade() { const r = this.r, s = this.scene, hid = [this.roomGroup, ...(this.unshadowed || [])]; for (const o of hid) { o.was = o.visible; o.visible = false; } s.overrideMaterial = this.depthMat; const cut = this.u.uCut.value; if (cut.lengthSq()) r.clippingPlanes = [new T.Plane(new T.Vector3(-cut.x, -cut.y, -cut.z), -cut.w)]; r.setRenderTarget(this.shadow); r.clear(); r.render(s, this.lampCam); r.clippingPlanes = []; s.overrideMaterial = null; for (const o of hid) o.visible = o.was; }
  // ---- one picture. focus: what is looked at (centre, radius), mm
  frame(time, focus) {
    const r = this.r, u = this.u, c = this.cam; if (!this.dirty && this.still >= this.want) return false; r.info.reset(); u.uTime.value = time; u.uDot.value = 2 * Math.tan(c.fov * Math.PI / 360) / (this.dirty ? this.a : this.b).height; const quiet = !this.dirty; this.dirty = false;
    this.ru.uBlur.value = Math.min(.02, Math.max(0, .0016 * (.257 / Math.tan(c.fov * Math.PI / 360) - 1)));
    this.detail?.(quiet || this.mmPerDot() < .3);
    if (!quiet) { this.still = 0; u.uStill.value = 0; u.uAmb.value = .7; u.uL.value.copy(this.key.dir); u.uE.value.copy(this.key.E); this.aim(this.key.dir, focus.center, focus.radius); this.shade(); c.clearViewOffset(); r.setRenderTarget(this.a); r.clear(); r.render(this.scene, c); this.show(this.a, 1, 1); return true; }
    const n = this.still, g1 = fr(n * .7548776662 + .5), g2 = fr(n * .5698402910 + .5), P = this.places, t = fr(n * .61803398875 + .5) * P.sum; let lo = 0, hi = P.c.length - 1; while (lo < hi) { const m = lo + hi >> 1; if (P.c[m] < t) lo = m + 1; else hi = m; }
    const L = V3(P.dir(lo % P.w + fr(n * .7320508 + .5) - .5, Math.floor(lo / P.w) + fr(n * .4142136 + .5) - .5)).normalize(), l = P.L(lo), lum = .2 * l[0] + .7 * l[1] + .1 * l[2]; u.uStill.value = 1; u.uAmb.value = 0; u.uL.value.copy(L); u.uE.value.set(...l).multiplyScalar(P.sum / lum); this.ru.uMean.value = P.sum / this.floorE(); this.aim(L, focus.center, focus.radius); this.shade();
    c.setViewOffset(this.b.width, this.b.height, tent(g1), tent(g2), this.b.width, this.b.height); r.setRenderTarget(this.b); r.clear(); r.render(this.scene, c); c.clearViewOffset();
    r.setRenderTarget(this.sum); if (!n) r.clear(); this.add.uniforms.uT.value = this.b.texture; this.quad.material = this.add; r.render(this.flat, this.fcam); this.still++; if (this.still >= Math.min(12, this.want)) this.show(this.sum, this.still, 0); return true;
  }
  floorE() { if (!this.fE) { const P = this.places; let s = 0; for (let y = 0; y < P.h / 2; y++) for (let x = 0; x < P.w; x++) { const i = y * P.w + x; s += (P.c[i] - (i ? P.c[i - 1] : 0)) * Math.max(0, P.dir(x, y)[2]); } this.fE = s; } return this.fE; }
  show(rt, n, ao) { const f = this.film.uniforms, c = this.cam; f.uT.value = rt.texture; f.uA.value = this.a.texture; f.uMix.value = ao ? 1 : Math.min(1, Math.max(0, (n - 11) / 20)); f.uDepth.value = rt.depthTexture || this.b.depthTexture; f.uN.value = n; f.uAO.value = ao; f.uNear.value = c.near; f.uFar.value = c.far; f.uTanY.value = Math.tan(c.fov * Math.PI / 360); f.uAspect.value = this.w / this.h; f.uPx.value.set(1 / rt.width, 1 / rt.height); this.quad.material = this.film; this.r.setRenderTarget(null); this.r.render(this.flat, this.fcam); }
  // too slow while moving: fewer dots until it is quick enough; all of them again when still
  pace(ms) { this.slow.push(ms); if (this.slow.length < 12) return; const m = this.slow.sort((a, b) => a - b)[6]; this.slow = []; const k = m > 36 ? Math.max(.4, this.move * .8) : m < 14 ? Math.min(1, this.move * 1.2) : this.move; if (Math.abs(k - this.move) > .05) { this.move = k; this.size(this.w, this.h); } }
}
const tent = u => u < .5 ? Math.sqrt(2 * u) - 1 : 1 - Math.sqrt(2 - 2 * u);      // near dots count more than far ones, as on film
const fr = x => x - Math.floor(x), padded = (b, n) => { const o = new Uint8Array(n * n * n * 4); for (let i = 0; i < n * n * n; i++) { o[4 * i] = b[3 * i]; o[4 * i + 1] = b[3 * i + 1]; o[4 * i + 2] = b[3 * i + 2]; o[4 * i + 3] = 255; } return o; };
