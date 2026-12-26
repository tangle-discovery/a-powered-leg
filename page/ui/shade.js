// How a piece meets the light. One program for every finish: the finishes stand in a small table (renders/materials.json), their patterns are worked out here in millimetres, so they stay sharp at any distance.
export const PATTERN = {none: 0, grain: 1, machined: 2, ground: 3, twill: 4, plies: 5, weave: 6, pcb: 7, paint: 8, soft: 9};
const env = `
uniform sampler2D uEnv; uniform vec3 uSH[9]; uniform float uAmb, uStill; uniform vec3 uL, uE; uniform highp sampler2DShadow uShadow; uniform mat4 uShadowM; uniform vec2 uShadowPx;
#define ENVMAP_TYPE_CUBE_UV
#include <cube_uv_reflection_fragment>
vec3 mirror(vec3 d, float r) { return textureCubeUV(uEnv, vec3(d.y, d.z, d.x), r).rgb; }
vec3 around(vec3 n) { return max(vec3(0.), uSH[0] + uSH[1]*n.y + uSH[2]*n.z + uSH[3]*n.x + uSH[4]*(n.x*n.y) + uSH[5]*(n.y*n.z) + uSH[6]*(3.*n.z*n.z-1.) + uSH[7]*(n.x*n.z) + uSH[8]*(n.x*n.x-n.y*n.y)); }
float dither(vec2 p) { return fract(52.9829189 * fract(dot(p, vec2(.06711056, .00583715)))); }
float seen(vec3 w, vec3 n) {                       // 1 where the lamp of this moment reaches, 0 in shadow
  float nl = dot(n, uL); vec4 q = uShadowM * vec4(w + n * uShadowPx.y * (1.2 + 2. * (1. - max(nl, 0.))), 1.); vec3 c = q.xyz / q.w; if (any(lessThan(c, vec3(0.))) || any(greaterThan(c, vec3(1.)))) return 1.;
  if (uStill > .5) return texture(uShadow, c);
  float s = 0., a = 0.; vec2 rim = min(c.xy, 1. - c.xy); float in_ = smoothstep(0., .12, min(rim.x, rim.y)); for (int i = 0; i < 9; i++) { float r = sqrt((float(i) + .5) / 9.) * uShadowPx.x * 7., t = a + float(i) * 2.4; s += texture(uShadow, vec3(c.xy + r * vec2(cos(t), sin(t)), c.z)); } return mix(1., s / 9., in_);
}`;
export const pieceV = `
#include <common>
#include <batching_pars_vertex>
attribute vec4 fin; attribute vec2 cloth; centroid varying vec3 vP, vN, vW, vNw, vTan; centroid varying vec2 vCloth; flat varying float vFin, vGlow, vRnd, vTurn;
void main() {
  float id = getIndirectIndex(gl_DrawID); mat4 B = getBatchingMatrix(id); vec4 w = modelMatrix * B * vec4(position, 1.); vP = position; vN = normal; vW = w.xyz; mat3 M = mat3(modelMatrix * B); vNw = M * normal; vCloth = cloth * .03 - 900.; vFin = fin.x; vTurn = fin.y; vTan = M * vec3(-position.y, position.x, 1e-3); vRnd = fract(sin(id * 12.9898) * 43758.5453);
  vGlow = getBatchingColor(id).x - 1.; gl_Position = projectionMatrix * viewMatrix * w;
}`;
export const pieceF = `
#include <common>
uniform sampler2D uFin; uniform vec3 uAccent; uniform float uTime, uClear, uDot; centroid varying vec3 vP, vN, vW, vNw, vTan; centroid varying vec2 vCloth; flat varying float vFin, vGlow, vRnd, vTurn;
${env}
float h1(vec3 p) { p = fract(p * vec3(.1031, .1030, .0973)); p += dot(p, p.yxz + 33.33); return fract((p.x + p.y) * p.z); }
float noise(vec3 p) { vec3 i = floor(p), f = p - i; f = f*f*(3. - 2.*f); return mix(mix(mix(h1(i), h1(i+vec3(1,0,0)), f.x), mix(h1(i+vec3(0,1,0)), h1(i+vec3(1,1,0)), f.x), f.y), mix(mix(h1(i+vec3(0,0,1)), h1(i+vec3(1,0,1)), f.x), mix(h1(i+vec3(0,1,1)), h1(i+vec3(1,1,1)), f.x), f.y), f.z); }
float fbm(vec3 p) { return .55*noise(p) + .28*noise(p*2.1 + 7.) + .17*noise(p*4.3 + 3.); }
vec3 bump(vec3 n, float h, float k) { vec3 dx = dFdx(vW), dy = dFdy(vW); float s = length(vNw) > 0. ? length(vNw) : 1.; dx /= s; dy /= s; vec3 a = cross(dy, n), b = cross(n, dx); float det = dot(dx, a); vec3 g = sign(det) * (dFdx(h) * a + dFdy(h) * b); return normalize(max(abs(det), 1e-9) * n - k * g); }
vec2 dfg(float nv, float r) { vec4 q = r * vec4(-1., -.0275, -.572, .022) + vec4(1., .0425, 1.04, -.04); float a = min(q.x*q.x, exp2(-9.28*nv))*q.x + q.y; return vec2(-1.04, 1.04)*a + q.zw; }
float D(float nh, float a) { float d = nh*nh*(a*a - 1.) + 1.; return a*a / (3.14159*d*d); }
uniform vec4 uCut;
void main() {
#ifdef CUT
  if (dot(vec4(vW, 1.), uCut) > 0.) discard;
#endif
  int f = int(vFin + .5); vec4 a = texelFetch(uFin, ivec2(0, f), 0), b = texelFetch(uFin, ivec2(1, f), 0), c = texelFetch(uFin, ivec2(2, f), 0), e = texelFetch(uFin, ivec2(3, f), 0), g = texelFetch(uFin, ivec2(4, f), 0);
  vec3 col = a.rgb, N = normalize(vNw), V = normalize(cameraPosition - vW), Nc; float metal = a.a, coat = b.z, coatR = b.w, tint = 1., specK = 1.; if (!gl_FrontFacing && dot(N, V) < 0.) N = -N;          // triangles smaller than a dot are often taken for their own back: only what truly looks away is turned round
  { float q = dot(N, V); if (q < .02) N = normalize(N + V * (.02 - q)); } vec3 Ng = N; Nc = N;
  int pat = int(c.z + .5); float px = max(length(dFdx(vP)), length(dFdy(vP))), big = noise(vP * .09 + vRnd * 31.), rough = mix(b.x, b.y, .5 + .8 * (.35*big + .65*noise(vP*.7 + vRnd*17.) - .5)); vec3 tow = vec3(0.); float aniso = 0.;
  vec3 an = abs(vN); vec2 face = an.z > max(an.x, an.y) ? vP.xy : an.x > an.y ? vP.yz : vP.xz;
  if (pat == 1) { float k = smoothstep(.30, .06, px); if (k > 0.) N = bump(N, noise(vP * 5.5) + .5*noise(vP * 11.), .010 * k * c.w); }
  else if (pat == 2 || pat == 3) {                  // turned: a groove round the axis; milled: arcs on flat faces; ground: finer
    float r = length(vP.xy), q = vTurn > .5 ? (an.z > .7 ? r : vP.z) : length(face + vec2(310., -170.)), p = pat == 3 ? .05 : vTurn > .5 ? .22 : .5, k = smoothstep(p * .5, p * .12, px); if (k > 0.) N = bump(N, abs(fract(q / p) - .5) * 1.4 + .8*noise(vec3(q * 2.7 / p, 0., 0.)), .012 * p * k);
    if (pat == 3) rough = mix(b.x, b.y, .3 + .25 * big); else rough += .06 * noise(vec3(q * 3., 2., 1.)) - .03; if (vTurn > .5) { aniso = .45; tow = normalize(vTan); }
  }
  else if (pat == 4) {                              // 2 x 2 twill, tows 2.0 mm: warp and weft mirror the lamp in two directions, that is what makes the pattern of real cloth
    vec2 q = vCloth / 2.; float fw = max(length(dFdx(q)), length(dFdy(q))); vec2 i = floor(q), fr = q - i - .5; bool t = fract((i.x + i.y) * .25) < .5; float across = t ? fr.x : fr.y, al = t ? fract((i.x + q.y) * .25) * 2. - .5 : fract((i.y + q.x) * .25) * 2. - 1.5; if (fw > 1.) al = 0.;
    vec3 dpx = dFdx(vW), dpy = dFdy(vW); vec2 dux = dFdx(vCloth), duy = dFdy(vCloth); float det = dux.x*duy.y - dux.y*duy.x; vec3 T = normalize((dpx*duy.y - dpy*dux.y) * sign(det) + 1e-7), Bt = normalize((dpy*dux.x - dpx*duy.x) * sign(det) + 1e-7); T = normalize(T - N*dot(N, T)); Bt = normalize(Bt - N*dot(N, Bt));
    float s = uStill > .5 ? smoothstep(1.5, .5, fw) : smoothstep(.62, .18, fw), fib = noise(vec3((t ? q.x : q.y) * 34., (t ? q.y : q.x) * .55, t ? 7. : 0.)); fib = mix(.5, fib, smoothstep(.10, .02, fw));
    float hx = -pow(abs(across * 2.), 3.) * sign(across) * .55, hy = -pow(clamp(abs(al - (t ? .5 : -.5)) , 0., 1.), 3.) * sign(al - (t ? .5 : -.5)) * .5; vec3 A = t ? T : Bt, L_ = t ? Bt : T; N = normalize(N - (A * hx + L_ * hy) * s * -.55);
    float edge = smoothstep(.5, .36, abs(across)); specK = mix(.72, mix(.25, 1., edge) * mix(.55, 1.25, fib), s); col *= mix(1., mix(.7, 1.5, fib), s); tow = L_; aniso = .8 * s; rough = mix(.42, .30, fib);
    vec3 wv = vec3(noise(vP * .11), noise(vP * .11 + 9.), noise(vP * .11 + 21.)) - .5; Nc = normalize(Ng + wv * .018);
  }
  else if (pat == 5) { float k = smoothstep(.5, .12, px / c.w), w = .5 + .5*sin(6.28318 * (vP.z + .06*noise(vP * .5)) / c.w); col *= mix(1., mix(.45, 1.9, w), k); }
  else if (pat == 6) { vec2 q = face / .9; float k = smoothstep(.9, .25, px), w = .5 + .5*sin(6.28318*q.x)*sin(6.28318*q.y); col *= mix(1., mix(.5, 1.5, w), k); N = bump(N, w, .06 * k); }
  else if (pat == 7) { vec2 q = face * .43, i = floor(q); float dd = 9.; for (int x = -1; x < 2; x++) for (int y = -1; y < 2; y++) { vec2 o = vec2(x, y), r = o + vec2(h1(vec3(i + o, 1.)), h1(vec3(i + o, 5.))) - fract(q); dd = min(dd, max(abs(r.x), abs(r.y))); } float w = fract(dd * 2.6), k = smoothstep(.30, .10, px) * smoothstep(.40, .46, w) * smoothstep(.76, .70, w); col = mix(col, vec3(.022, .034, .030), k); }
  else if (pat == 8) { N = bump(N, noise(vP * .9), .012 * smoothstep(1.2, .3, px)); Nc = N; col *= .96 + .08 * big; }
  else if (pat == 9) col *= .92 + .16 * noise(vP * .5);
  if (pat != 4 && pat != 8 && coat > 0.) Nc = normalize(mix(Ng, N, .3));
  { float q = dot(N, V); if (q < .02) N = normalize(N + V * (.02 - q)); q = dot(Nc, V); if (q < .02) Nc = normalize(Nc + V * (.02 - q)); }      // flat triangles stand for a round edge: no mirror may look into the piece
  float dotmm = distance(cameraPosition, vW) * uDot;                              // how much of the leg one dot covers, from the distance: what the neighbouring dots tell is noise where triangles are smaller than a dot
  { float w = length(fwidth(Ng)) * smoothstep(1.2, .5, dotmm); rough = sqrt(clamp(rough*rough + min(.10, w*w*.35), 0., 1.)); coatR = sqrt(clamp(coatR*coatR + min(.06, w*w*.30), 0., 1.)); }                       // a curved edge smaller than a dot spreads its glint instead of sparkling
  { float far = smoothstep(.5, 2.4, dotmm); rough = sqrt(clamp(rough*rough + .10 * far, 0., 1.)); coatR = sqrt(clamp(coatR*coatR + .16 * far, 0., 1.)); }          // from afar one dot covers a whole edge: its glint is spread over the dot
  rough = clamp(rough, .05, 1.); float nv = clamp(dot(N, V), 1e-3, 1.), nl = max(dot(N, uL), 0.), vis = nl > 0. || dot(Ng, uL) > 0. ? seen(vW, Ng) : 0.;
  float f0d = pow((c.x - 1.) / (c.x + 1.), 2.); vec3 F0 = mix(vec3(f0d), col, metal), dif = col * (1. - metal); vec2 ab = dfg(nv, rough); float ess = ab.x + ab.y; vec3 Fs = F0*ab.x + ab.y; Fs *= 1. + F0 * (1./max(ess, .1) - 1.);
  vec3 R = reflect(-V, N); if (aniso > 0.) { vec3 bn = normalize(cross(cross(tow, V), tow)); vec3 bent = normalize(mix(N, bn, aniso * (1. - rough*rough*.5) * .62)); R = reflect(-V, bent); }
  float hor = clamp(1. + 1.4*dot(R, Ng), 0., 1.); float w = uStill * smoothstep(.24, .42, rough) * (1. - smoothstep(.0, .1, aniso)), blockd = dot(Ng, uL) > .04 ? vis : 1., occ = mix(1., mix(.12, 1., blockd) , uStill) * hor*hor;
  vec3 H = normalize(V + uL); float nh = max(dot(N, H), 0.), vh = max(dot(V, H), 0.), al = rough*rough, k = al*.5, G = .25 / ((nl*(1.-k)+k) * (nv*(1.-k)+k));
  vec3 lit = dif * (around(N) * uAmb + uE * nl * vis) * .3183099 + Fs * mirror(R, rough) * specK * (1. - w) * occ + uE * nl * vis * D(nh, max(al, .04)) * G * (F0 + (1. - F0) * pow(1. - vh, 5.)) * w * specK;
  if (e.a > 0.) lit += dif * e.a * pow(1. - nv, 3.) * around(N) * .5;
  if (coat > 0.) { float cv = clamp(dot(Nc, V), 1e-3, 1.), f0 = pow((c.y - 1.) / (c.y + 1.), 2.); vec2 q = dfg(cv, coatR); float Fc = f0*q.x + q.y; lit = lit * (1. - coat*Fc) + coat * Fc * mirror(reflect(-V, Nc), coatR) * mix(1., mix(.25, 1., blockd), uStill) * clamp(1. + 1.4*dot(reflect(-V, Nc), Ng), 0., 1.); }
  lit += e.rgb * 1.6; float alpha = 1.;
  if (uClear > .5) { float t = g.x; vec3 sp = Fs * mirror(R, rough) * occ; alpha = 1. - t * (1. - Fs.x) * (.3333 * (a.r + a.g + a.b)); lit = sp + dif * around(N) * .3183 * (1. - t) * (1. - metal); alpha = clamp(alpha, 0., 1.); }
  if (vGlow > .001) { float p = .72 + .28 * sin(uTime * 4.2), fr = pow(1. - nv, 1.5); lit = mix(lit, uAccent * (.35 + 1.5 * fr), clamp(vGlow, 0., 1.) * p * .8); alpha = max(alpha, .5); }
  else if (vGlow < -.001) lit *= 1. - .82 * clamp(-vGlow, 0., 1.);
  { float top = max(lit.r, max(lit.g, lit.b)); lit *= min(1., mix(uStill > .5 ? 3.5 : 2.5, .9, smoothstep(.7, 2.2, dotmm)) / max(top, 1e-4)); if (uStill < .5) lit /= 1. + min(top, 9.); }          // moving: glints are squeezed before the dots of an edge are averaged, and let out again afterwards (filmF)
  gl_FragColor = vec4(lit, alpha);
}`;
export const roomV = `varying vec3 vW; void main() { vec4 w = modelMatrix * vec4(position, 1.); vW = w.xyz; gl_Position = projectionMatrix * viewMatrix * w; }`;
export const roomF = `
uniform sampler2D uPlate; uniform vec3 uEye, uRight, uUp, uLook; uniform vec2 uTan; uniform float uFloor, uSoft, uMean, uBlur; varying vec3 vW;
${env}
vec3 plate(vec2 p, float l) { float o = max(-p.x, p.x - 1.); if (uFloor > .5 && o > 0.) { p.x = clamp(p.x, 0., 1.); l = max(l, min(4., log2(1. + o * 300.))); } else p.x = abs(mod(p.x + 1., 2.) - 1.);      /* beyond what was drawn of the room the wall goes on mirrored, the floor runs out into the colour of its middle, so that the lamp's pool ends */
  vec3 s = textureLod(uPlate, clamp(p, .003, .997), l).rgb; if (uFloor > .5 && o > 0.) s = mix(s, textureLod(uPlate, vec2(.5, clamp(p.y, .003, .997)), 5.).rgb, smoothstep(0., .22, o)); return s * 2.; }
void main() {
  vec3 d = vW - uEye; float z = max(dot(d, uLook), 1.); vec2 p = vec2(dot(d, uRight), dot(d, uUp)) / z / uTan * .5 + .5; vec3 c = vec3(0.); float far = uFloor > .5 ? smoothstep(500., 2600., z - 2500.) + smoothstep(700., 1700., 2500. - z) : 1., r = uBlur * clamp(far, 0., 1.);
  if (r < .0004) c = plate(p, 0.); else { float a = dither(gl_FragCoord.xy) * 6.283; for (int i = 0; i < 14; i++) { float q = sqrt((float(i) + .5) / 14.) * r, t = a + float(i) * 2.4; c += plate(p + q * vec2(cos(t), sin(t) * 1.3333), log2(max(r * 700., 1.))); } c /= 14.; }
  if (uFloor > .5) { float nl = max(uL.z, 0.), s = seen(vW, vec3(0., 0., 1.)); c *= uStill > .5 ? max(0., 1. - uMean * nl * (1. - s)) : 1. - uSoft * (1. - s); }
  if (uStill < .5) c /= 1. + max(c.r, max(c.g, c.b)); gl_FragColor = vec4(c, 0.);
}`;
export const quadV = `varying vec2 vUv; void main() { vUv = uv; gl_Position = vec4(position.xy, 0., 1.); }`;
export const addF = `uniform sampler2D uT; varying vec2 vUv; void main() { gl_FragColor = vec4(min(texture2D(uT, vUv).rgb, vec3(40.)), 1.); }`;
export const filmF = `
uniform sampler2D uT, uDepth, uA; uniform float uMix; uniform highp sampler3D uFilm; uniform float uN, uAO, uNear, uFar, uTanY, uAspect, uGrain, uLiftY; uniform vec2 uPx; varying vec2 vUv;
float dist(vec2 p) { float z = texture2D(uDepth, p).x; return uNear * uFar / (uFar - z * (uFar - uNear)); }
float dither(vec2 p) { return fract(52.9829189 * fract(dot(p, vec2(.06711056, .00583715)))); }
vec3 at(vec2 p, float z) { return vec3((p * 2. - 1.) * vec2(uTanY * uAspect, uTanY) * z, -z); }
vec3 let_out(vec3 c) { return c / max(1. - max(c.r, max(c.g, c.b)), .05); }
void main() {
  vec4 t = texture2D(uT, vUv); vec3 c = t.rgb / uN; if (uAO > 0.) c = let_out(c); if (uMix < 1.) c = mix(let_out(texture2D(uA, vUv).rgb), c, uMix);
  // from afar a rounded edge is smaller than a dot and flares up here and there: no dot of the leg may be brighter than the brightest beside it
  if (uAO > 0. && t.a > .5) { float z = dist(vUv), far = 1. - smoothstep(9., 20., 16. / (z * uTanY * 2. * uPx.y)); if (far > 0. && z < uFar * .5) { float m = 0.; for (int i = 0; i < 4; i++) { vec2 o = i < 2 ? vec2(float(i * 2 - 1), 0.) : vec2(0., float(i * 2 - 5)); vec4 s = texture2D(uT, vUv + o * uPx); if (s.a > .5) { vec3 b = let_out(s.rgb / uN); m = max(m, max(b.r, max(b.g, b.b))); } } float top = max(c.r, max(c.g, c.b)); if (m > 0. && top > m) c *= mix(1., m / top, far); } }
  // corners get darker within 16 mm; where that is only a few dots there would be nothing but the pattern of the sampling, so it fades
  if (uAO > 0. && t.a > .5) { vec2 o0 = (floor(vUv / uPx) + .5) * uPx; float z = dist(o0); if (z < uFar * .5) { vec3 P = at(o0, z), dx = at(o0 + vec2(uPx.x, 0.), dist(o0 + vec2(uPx.x, 0.))) - P, dx2 = P - at(o0 - vec2(uPx.x, 0.), dist(o0 - vec2(uPx.x, 0.))), dy = at(o0 + vec2(0., uPx.y), dist(o0 + vec2(0., uPx.y))) - P, dy2 = P - at(o0 - vec2(0., uPx.y), dist(o0 - vec2(0., uPx.y)));
    vec3 n = normalize(cross(abs(dx.z) < abs(dx2.z) ? dx : dx2, abs(dy.z) < abs(dy2.z) ? dy : dy2)); float R = 16., o = 0., a = dither(gl_FragCoord.xy) * 6.283; for (int i = 0; i < 12; i++) { float q = (float(i) + .5) / 12., t = a + float(i) * 2.4; vec2 u = o0 + vec2(cos(t), sin(t) * uAspect) * q * q * R / (z * uTanY * uAspect * 2.); vec3 S = at(u, dist(u)) - P; float l = length(S); o += max(0., dot(S, n) / l - .12) * smoothstep(R * 2., R * .4, l); } c *= mix(1., clamp(1. - o / 12. * 2.1, .15, 1.), uAO * smoothstep(5., 13., R / (z * uTanY * 2. * uPx.y))); } }
  vec2 q = vUv - .5; c *= 1. - .30 * dot(q, q); vec3 l = clamp((log2(max(c, 1e-6)) + 12.) / 18., 0., 1.) * 31. / 32. + .5 / 32.; vec3 s = texture(uFilm, l).rgb;
  float g = fract(sin(dot(gl_FragCoord.xy + uGrain, vec2(12.9898, 78.233))) * 43758.5453) - .5; s += g * (.006 + .016 * sqrt(clamp(s.g * (1. - s.g), 0., .25))); gl_FragColor = vec4(s, 1.);
}`;

// the man: his own colours and folds, in the light of the workshop
export const manV = `
#include <common>
#include <skinning_pars_vertex>
varying vec3 vW, vNw; varying vec2 vUv;
void main() {
  #include <skinbase_vertex>
  #include <beginnormal_vertex>
  #include <skinnormal_vertex>
  #include <begin_vertex>
  #include <skinning_vertex>
  vec4 w = modelMatrix * vec4(transformed, 1.); vW = w.xyz; vNw = mat3(modelMatrix) * objectNormal; vUv = uv; gl_Position = projectionMatrix * viewMatrix * w;
}`;
export const manF = `
#include <common>
uniform sampler2D uMap, uNormal; uniform vec3 uCol; uniform float uRough, uSkin, uGone; varying vec3 vW, vNw; varying vec2 vUv;
${env}
void main() {
  if (uGone > 0. && fract(52.9829189 * fract(dot(floor(gl_FragCoord.xy), vec2(.06711056, .00583715)))) < uGone) discard;
  vec3 col = uCol, N = normalize(vNw), V = normalize(cameraPosition - vW); if (!gl_FrontFacing) N = -N;
  #ifdef MAP
    col *= texture2D(uMap, vUv).rgb;
  #endif
  vec3 Ng = N; float rr = 0.;
  #ifdef BUMP
    { vec3 dx = dFdx(vW), dy = dFdy(vW), a = cross(dy, N), b = cross(N, dx); vec2 ux = dFdx(vUv), uy = dFdy(vUv); vec3 t = a * ux.x + b * uy.x, s = a * ux.y + b * uy.y; float k = max(dot(t, t), dot(s, s)); if (k > 0.) { vec3 m = texture2D(uNormal, vUv).xyz * 2. - 1.; float tx = max(length(ux), length(uy)) * float(textureSize(uNormal, 0).x), near = smoothstep(2.2, .7, tx); rr = 1. - length(m); m.xy *= near; k = inversesqrt(k); N = normalize(t * k * m.x + s * k * m.y + N * max(m.z, .1)); } }
  #endif
  float nv = clamp(dot(N, V), 1e-3, 1.), nl = max(dot(N, uL), 0.), gl = dot(Ng, uL), vis = gl > 0. ? seen(vW, Ng) * (uStill > .5 ? 1. : smoothstep(0., .35, gl)) : 0., soft = uSkin * .18;      // moving: the lamp runs out towards the side that looks away, no line across arm and shin
  vec3 dif = col * .3183099 * (around(N) * uAmb + uE * vis * mix(vec3(nl), vec3(clamp((dot(N, uL) + soft) / (1. + soft), 0., 1.)), vec3(1., .5, .3) * uSkin));
  vec3 dn = max(abs(dFdx(N)), abs(dFdy(N))); float r = clamp(sqrt(uRough * uRough + min(.25, dot(dn, dn) * .5) + clamp(rr, 0., .3)), .1, 1.), f = .04 + .96 * pow(1. - nv, 5.) * (1. - r) * (1. - r); vec3 lit = dif + f * (1. - r * .75) * mirror(reflect(-V, N), r) * mix(1., .35, uSkin * 0.);
  float top = max(lit.r, max(lit.g, lit.b)); if (uStill < .5) lit /= 1. + min(top, 9.); gl_FragColor = vec4(lit, 1.);
}`;

// the cut face of a piece on the way into its material. Places are counted from the point the way leads to, in millimetres, so they stay exact down to an atom
export const cutV = `varying vec3 vW; void main() { vec4 w = modelMatrix * vec4(position, 1.); vW = w.xyz; gl_Position = projectionMatrix * viewMatrix * w; }`;
export const cutF = `
#include <common>
varying vec3 vW; uniform vec3 uO, uE1, uE2, uN; uniform float uS, uPxMm, uKind, uSpoil, uGrain, uSkin, uFilmT, uPasses, uDeep; uniform vec2 uAt, uCell, uPhase, uField, uBigP, uBall; uniform vec4 uLine, uThread; uniform float uBig, uHalf; uniform highp sampler2D uLoop; uniform int uLoops; uniform ivec2 uWhole, uBigW; uniform vec3 uPlate, uMean; uniform sampler2D uSeed, uCellC, uCellN;
${env}
vec2 dfg(float nv, float r) { vec4 q = r * vec4(-1., -.0275, -.572, .022) + vec4(1., .0425, 1.04, -.04); float a = min(q.x*q.x, exp2(-9.28*nv))*q.x + q.y; return vec2(-1.04, 1.04)*a + q.zw; }
// grains by lot: which one, how far to its edge and to the second edge, and which way the edge lies
void vor(vec2 s, ivec2 whole, out vec4 S1, out float e, out float e2, out vec2 en) {
  vec2 i0 = floor(s), f = s - i0, b1 = vec2(0.); S1 = vec4(0.); float best = 9.; ivec2 I = ivec2(i0) + whole;
  for (int y = -1; y < 2; y++) for (int x = -1; x < 2; x++) { ivec2 o = ivec2(x, y); vec4 S = texelFetch(uSeed, (I + o) & 63, 0); vec2 r = vec2(o) + S.xy - f; float l = dot(r, r); if (l < best) { best = l; b1 = r; S1 = S; } }
  e = 9.; e2 = 9.; en = vec2(1., 0.); for (int y = -2; y < 3; y++) for (int x = -2; x < 3; x++) { ivec2 o = ivec2(x, y); vec4 S = texelFetch(uSeed, (I + o) & 63, 0); vec2 r = vec2(o) + S.xy - f, g = r - b1; float l = dot(g, g); if (l < 1e-7) continue; vec2 u = g / sqrt(l); float k = dot(.5 * (r + b1), u); if (k < e) { e2 = e; e = k; en = u; } else e2 = min(e2, k); }
}
vec2 turn(vec2 p, float a) { float c = cos(a), s = sin(a); return vec2(c*p.x + s*p.y, -s*p.x + c*p.y); }
void main() {
  vec3 q = vW - uO; vec2 p = vec2(dot(q, uE1), dot(q, uE2)) / uS; float px = 1. / uPxMm, d = 1e9; vec2 away = vec2(0., 1.); float gap = 0.;
  if (uKind < .5 || uKind > 1.5) {                  // how deep under its surface
    d = uLine.z - dot(p, uLine.xy); if (uKind > 2.5) d = min(d, 2. * uHalf - d); if (uPxMm < (uKind > 2.5 && uKind < 3.5 ? 700. : 3000.)) { vec2 g = p + uAt; bool in_ = false; d = 1e9; for (int i = 0; i < uLoops; i++) { vec4 l = texelFetch(uLoop, ivec2(i & 255, i >> 8), 0); vec2 a = l.xy, b = l.zw, e = b - a, w = g - a; vec2 o = w - e * clamp(dot(w, e) / max(dot(e, e), 1e-12), 0., 1.); d = min(d, length(o)); if ((a.y > g.y) != (b.y > g.y) && g.x < e.x * (g.y - a.y) / e.y + a.x) in_ = !in_; } if (!in_) discard; } else if (d < 0.) discard;
  } else {                                          // the coil: in which wire
    if (uPxMm < 3000.) { vec2 g = p + uAt; for (int i = 0; i < uLoops; i++) { vec4 l = texelFetch(uLoop, ivec2(i & 255, i >> 8), 0); vec2 w = g - l.xy; float k = l.z - length(w); if (k > -1e-4 && d > 1e8) { d = k; away = normalize(w); } } if (d > 1e8) discard; } else { vec2 w = p + uLine.xy; d = uLine.z - length(w); away = normalize(w); if (d < 0.) discard; }
    if (uSpoil > .5) { float a = abs(atan(away.x, away.y)) * uLine.z; gap = smoothstep(.0065, .005, a); }
  }
  vec3 col, F; vec3 n = vec3(0., 0., 1.); float metal = 1., rough = .42; float film = uKind > 1.5 ? 0. : uKind < .5 ? uPlate.x + uPlate.y + uPlate.z : uFilmT * (uSpoil > .5 ? 1. / uPasses : 1.);
  if (d < film && gap > .5) discard;
  if (d < film) {
    if (uKind < .5) { float e = min(abs(d - uPlate.x), abs(d - uPlate.x - uPlate.y)); col = d < uPlate.x || d > uPlate.x + uPlate.y ? vec3(.62, .58, .52) : vec3(.93, .46, .30); rough = .3; col *= 1. - .35 * smoothstep(px * 1.6, px * .5, e); }
    else { float one = uFilmT / uPasses, k = d / one, e = abs(fract(k + .5) - .5) * one; col = mix(vec3(.40, .13, .025), vec3(.55, .22, .05), .5 + .5 * sin(floor(k) * 2.4)); metal = 0.; rough = .22; col *= 1. - .45 * smoothstep(px * 1.4, px * .4, e) * smoothstep(3., 8., one / px); }
  } else {
    vec4 S1, B1; float e, e2, be = 9., be2 = 9.; vec2 en, ben = vec2(0.), s = p / uGrain; if (uBig > 0.) vor(p / uBig + uBigP, uBigW, B1, be, be2, ben); be *= uBig;
    if (uKind > 1.5 && uKind < 2.5) s = turn(p, B1.w * 6.283) / (uGrain * vec2(5., 1.));
    vor(s + uPhase, uWhole, S1, e, e2, en); e *= uGrain; e2 *= uGrain;
    vec3 base = uKind < .5 ? vec3(.46, .44, .42) : uKind < 1.5 ? vec3(.90, .42, .26) : vec3(.50, .50, .51); base *= .80 + .34 * S1.z; rough = uKind < .5 ? .40 + .12 * S1.w : .34 + .16 * S1.w; n = normalize(vec3((S1.xy - .5) * .16, 1.));
    float seenG = smoothstep(2., 9., uGrain / px); n = normalize(mix(vec3(0., 0., 1.), n, seenG)); base = mix(uKind < .5 ? vec3(.45, .43, .41) : uKind < 1.5 ? vec3(.88, .41, .25) : vec3(.485, .485, .495), base, seenG);
    float etch = uGrain * .018, near = smoothstep(4e5, 5e4, uPxMm), g = smoothstep(max(etch, px * .8), 0., e) * near * seenG; n = normalize(n + vec3(en * g * .7, 0.)); base *= 1. - .45 * g;
    if (uKind < .5) { float pocket = smoothstep(.055, .035, e2 / uGrain) * smoothstep(.055, .035, e / uGrain) * near * seenG; base = mix(base, vec3(.80, .74, .62), pocket * .8); }
    if (uKind > 1.5 && uKind < 2.5) {               // steel: the grains that stood in the heat, needles in them, balls of carbide
      float sb = smoothstep(2., 9., uBig / px); base *= mix(1., .82 + .36 * B1.z, sb); n = normalize(n + vec3((B1.xy - .5) * .14 * sb, 0.)); base *= 1. - .5 * smoothstep(max(uBig * .012, px * .8), 0., be) * sb * near;
      vec2 c = p / uBall.y, i = floor(c), f = c - i; vec4 S = texelFetch(uSeed, (ivec2(i) + 23) & 63, 0); vec2 o = f - .5 - (S.zw - .5) * .5; float r = uBall.x / uBall.y * .5, l = length(o), a = clamp((r - l) * uBall.y / px + .5, 0., 1.) * smoothstep(1.2, 4., uBall.x / px); base = mix(base, vec3(.92, .90, .85), a); n = normalize(mix(n, normalize(vec3(o / r * .5, 1.)), a)); base *= 1. - .5 * smoothstep(r * 1.25, r, l) * (1. - a) * smoothstep(3., 9., uBall.x / px);
    } else if (uKind > 2.5 && uKind < 3.5) {        // laminate: layers crosswise in turn, threads in resin
      float at_ = d / uThread.z, lying = step(1., mod(at_, 2.)), sq = uThread.y, D = uThread.x, see = smoothstep(2., 6., sq / px); vec2 c = vec2(dot(p, vec2(-uLine.y, uLine.x)), d - uLine.w) / sq; float j0 = floor(c.y / .866 + .5), l = 1e9; vec4 S; vec2 o; for (float q = -1.; q < 2.; q++) { float j = j0 + q, h = .5 * mod(abs(j), 2.), k = floor(c.x - h + .5); vec4 T = texelFetch(uSeed, (ivec2(k, j) + 31) & 63, 0); if (lying > .5) T = texelFetch(uSeed, (ivec2(9, j) + 31) & 63, 0); vec2 z = vec2(c.x - h - k, c.y - j * .866) * sq - (T.xy - .5) * (sq - D) * .8; float m = lying > .5 ? abs(z.y) : length(z); if (m < l) { l = m; o = z; S = T; } } float a = clamp((D * .5 - l) / px + .5, 0., 1.);
      vec3 thr = lying > .5 ? vec3(.15, .15, .16) : vec3(.40, .40, .42), res = vec3(.045, .036, .028); float part = lying > .5 ? .75 : .59; base = mix(mix(res, thr, part), mix(res, thr * (.9 + .2 * S.z), a), see); base *= 1. - .6 * smoothstep(max(.004, px), 0., abs(fract(at_ + .5) - .5) * uThread.z) * smoothstep(20., 60., uThread.z / px);
      n = lying > .5 ? normalize(vec3(uLine.xy * o.y / D * -1.2 * a * see, 1.)) : vec3(0., 0., 1.); rough = mix(.5, lying > .5 ? .34 : .42, a); metal = .35 * a * see; float g2 = smoothstep(3., 12., uGrain / px); base *= mix(1., .8 + .4 * S1.z, g2 * a);
    } else if (uKind > 3.5) {                       // the coat of the wound foil: grains of powder, each baked of small crystals, pores between, the foil in the middle
      float foil = clamp((uFilmT * .5 - abs(d - uHalf)) / px + .5, 0., 1.), sb = smoothstep(2., 8., uBig / px), hole = clamp((uBig * (.02 + .05 * B1.z) - be) / px + .5, 0., 1.); vec3 grain = vec3(.21, .205, .20) * (.8 + .4 * B1.w) * mix(1., .75 + .5 * S1.z, seenG); base = mix(vec3(.15), mix(grain * (1. - .4 * g), vec3(.018), hole), sb); metal = .15 * (1. - hole); rough = .5; n = normalize(mix(vec3(0., 0., 1.), n, seenG * (1. - hole))); base = mix(base, vec3(.80, .81, .83), foil); metal = mix(metal, 1., foil); rough = mix(rough, .3, foil); if (foil > .5) n = vec3(0., 0., 1.);
    }
    float inS = uKind < .5 && uSpoil < .5 ? clamp((uSkin * .5 - e) / px + .5, 0., 1.) : 0.; col = base;
    float a = uKind < .5 ? (S1.w - .5) * .18 : uKind > 2.5 && uKind < 3.5 ? (S1.w - .5) * .9 : uKind > 3.5 ? (S1.w - .5) * .5 : S1.w * 1.5708; vec2 c = turn(p, a) / uCell; float t = smoothstep(1.5, 6., uCell.x / px); vec2 dx = turn(dFdx(p), a) / uCell, dy = turn(dFdy(p), a) / uCell;
    vec4 cc = textureGrad(uCellC, c + .5, dx, dy); vec3 cn = textureGrad(uCellN, c + .5, dx, dy).xyz * 2. - 1.; cn.xy = turn(cn.xy, -a);
    vec3 atoms = cc.rgb; col = mix(base * (t > 0. ? cc.rgb / uMean : vec3(1.)), atoms, smoothstep(3., 14., uCell.x / px)); n = normalize(mix(n, normalize(cn + vec3(0., 0., .001)), t)); metal = mix(metal, .35, t); rough = mix(rough, .45, t);
    if (inS > 0.) { vec2 z = c + .5 + vec2(sin(c.y * 17.3 + 4. * sin(c.x * 7.1)), sin(c.x * 13.7 + 4. * sin(c.y * 9.3))) * .4; vec3 mix_ = mix(uMean * .62, textureGrad(uCellC, z, dx, dy).rgb * .8, t); col = mix(col, mix_, inS * smoothstep(.2, 1.5, uSkin / px)); }
  }
  vec3 N = normalize(uE1 * n.x + uE2 * n.y + uN * n.z), V = normalize(cameraPosition - vW), R = reflect(-V, N); float nv = clamp(dot(N, V), 1e-3, 1.), nl = max(dot(N, uL), 0.), vis = nl > 0. ? seen(vW, uN) : 0.; F = mix(vec3(.05), col, metal); vec2 ab = dfg(nv, rough);
  vec3 dif = col * (1. - metal * .55); vec3 lit = dif * (around(N) * max(uAmb, 0.) + uE * nl * vis) * .3183099 + (F * ab.x + ab.y) * mirror(R, max(rough, .3)) * .8; { vec2 z = abs(p) / uField; lit *= 1. - uDeep * .75 * smoothstep(1., .97, max(z.x, z.y)); }
  float top = max(lit.r, max(lit.g, lit.b)); lit *= min(1., 2.5 / max(top, 1e-4)); if (uStill < .5) lit /= 1. + min(top, 9.); gl_FragColor = vec4(lit, .4);
}`;
// atoms: each a ball, worked out on a flat square that faces the eye
export const ballV = `attribute vec4 at; attribute vec4 tint; uniform float uS, uGrow; uniform vec3 uO, uE1, uE2, uN; varying vec2 vQ; varying vec3 vC, vW, vT; varying float vR, vDim; uniform float uCellOnly;
void main() { vR = at.w * uS * uGrow; vC = uO + (uE1 * at.x + uE2 * at.y + uN * at.z) * uS; vec3 r = vec3(viewMatrix[0].x, viewMatrix[1].x, viewMatrix[2].x), u = vec3(viewMatrix[0].y, viewMatrix[1].y, viewMatrix[2].y); vQ = position.xy; vT = tint.rgb; vDim = mix(1., .62, uCellOnly * (1. - tint.a)); vW = vC + (r * position.x + u * position.y) * vR; gl_Position = projectionMatrix * viewMatrix * vec4(vW, 1.); }`;
export const ballF = `
#include <common>
varying vec2 vQ; varying vec3 vC, vW, vT; varying float vR, vDim; uniform vec3 uN, uO; uniform float uS, uThick; uniform mat4 projectionMatrix;
${env}
void main() {
  float r2 = dot(vQ, vQ); if (r2 > 1.) discard; vec3 V = normalize(cameraPosition - vC), N; { vec3 s = (vW - vC) / vR; N = normalize(s - V * dot(s, V) + V * sqrt(1. - r2)); }
  vec3 P = vC + N * vR; vec4 c = projectionMatrix * viewMatrix * vec4(P, 1.); gl_FragDepth = c.z / c.w * .5 + .5; float nv = max(dot(N, V), 0.), nl = max(dot(N, uL), 0.), under = clamp(dot(P - uO, uN) / uS / uThick + 1., 0., 1.), occ = mix(.18, 1., under * (.55 + .45 * max(dot(N, uN), 0.)));
  vec3 lit = vT * (around(N) * max(uAmb, .0) + uE * nl * mix(.25, 1., under)) * .3183099 * occ + (.04 + .22 * pow(1. - nv, 5.)) * mirror(reflect(-V, N), .32) * occ; lit *= vDim; float top = max(lit.r, max(lit.g, lit.b)); if (uStill < .5) lit /= 1. + min(top, 9.); gl_FragColor = vec4(lit, .4);
}`;
