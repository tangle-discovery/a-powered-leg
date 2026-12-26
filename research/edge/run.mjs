// Whose fall was it?  node run.mjs <commit> <gate|ceiling|train|test> <part> <parts>    Rules: PREDICTION.md. One command for all of it: all.sh
// ceiling: each fall is replayed from one snapshot while only one side's joint torques are open to a search that sees the whole future (clairvoyant).
// train/test: one causal reflex per kind of fall, that sees only delayed signals, tuned on some falls and counted on others.
import fs from 'fs';
const [, , commit, mode, part = 0, parts = 1] = process.argv, { createWalker } = await import(`./frozen/${commit}/walker.js`);
const { max, min, abs, floor, sqrt, exp } = Math, WATCH = 10, HOLD = 1.2, PRE = 0.25, DEVICE = 0.05, T1 = 1.25;
const EVALS = +(process.env.EVALS || 120), PER = +(process.env.PER || 12), NTRAIN = +(process.env.NTRAIN || 8), NGATE = +(process.env.NGATE || 40), SEED = +(process.env.SEED || 7301), dir = `runs/${commit}${process.env.TAG || ''}`; fs.mkdirSync(dir, { recursive: true });
const HEAR = 0.010, LAGLEG = 0.005, LAGBODY = 0.05;       // s, assumed: sensor to controller, motor torque rise, muscle activation rise
function rng(s) { return () => { s |= 0; s = s + 0x6D2B79F5 | 0; let t = Math.imul(s ^ s >>> 15, 1 | s); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
const STRATA = ['trip prosthetic', 'trip sound', 'shove forward', 'shove back'];
function draw(seed, st, i, fix = {}) { const r = rng(seed * 1000003 + st * 100003 + i * 101), u = (a, b) => a + (b - a) * r();
  const o = { limb: 'powered', mass: u(60, 100), height: u(1.6, 1.9), speed: u(.75, .85), strength: u(.8, 1.2), residualHip: u(.55, .85), delay: u(.07, .12), mu: u(.45, .8), ...fix };
  return { st, i, o, t: u(2.5, 3.8), at: u(.10, .79), F: u(100, 300) * (st === 3 ? -1 : 1) }; }
let hook = null; const relay = a => hook?.(a), mkW = o => createWalker({ ...o, hook: relay });
function end(w, snap, td, e, act) {                        // one ending, judged by the rule in decisions.jsonl: 10 s, not fallen, within 0.25 m/s
  w.load(snap); hook = act; const r = w.raw; let pushed = !e || e.F === undefined, s, av = 0, n = 0;
  if (e && e.x !== undefined) w.addObstacle(e.x, e.h, .125, e.leg);
  while (true) { for (let k = 0; k < 40; k++) { if (!pushed && r.t >= e.t - 1e-9) { pushed = true; w.push(e.F, .2, 1.1); } r.tick(); } s = w.state(); if (s.cause) return { ok: false, fell: true, t: r.t - td, cause: s.cause };
    if (r.t - td > WATCH - HOLD) { av += s.com.vx; n++; } if (r.t - td > WATCH) break; }
  const err = abs(av / n - w.config.speed); return { ok: err < .25, fell: false, t: WATCH, err, cause: err < .25 ? '' : 'upright, not back at speed', hit: r.obst.some(b => b.trip) }; }
const vary = (e, r) => e.F !== undefined ? { F: e.F * (1 + .1 * (r() - .5)), t: e.t + .02 * (r() - .5) } : { x: e.x + .01 * (r() - .5), h: e.h + .01 * (r() - .5), leg: e.leg };
// ---- where a side may add torque. target: function(a, u) -> list of wished extra torques in shares of the amplitudes; everything ends inside the side's own limits
const lerp = (p, a, n, u) => { const x = min(max(u, 0), .99999) * (n - 1), i = floor(x); return p[a + i] + (x - i) * (p[a + i + 1] - p[a + i]); }, lim1 = x => max(-1, min(1, x));
function legSide(td, start, amp, big, want, lagT = LAGLEG) { const y = [0, 0], g = .001 / lagT; return a => { const l = a.legs[1], tt = a.t - td, u = (tt - start) / (T1 - start), on = u >= 0 && u <= 1, z = want(a, u, on); if (big) l.big = tt >= 0 ? big : 1;
  for (let k = 0; k < 2; k++) y[k] += g * ((on ? lim1(z[k]) : 0) - y[k]); const k = amp * a.M / 80; l.tk += k * y[0]; l.ta += k * y[1]; }; }
function bodySide(td, start, want, able) { const y = [0, 0, 0, 0, 0, 0], g = .001 / LAGBODY; return a => { const tt = a.t - td, u = (tt - start) / (T1 - start), on = u >= 0 && u <= 1, z = want(a, u, on), [s, l] = a.legs, v = a.v, M = a.M, m = a.muscle;
  for (let k = 0; k < (able ? 6 : 4); k++) y[k] += g * ((on ? lim1(z[k]) : 0) - y[k]); if (tt < start) return;
  [s, l].forEach((q, i) => { const x = q.tauH + 2.4 * M * y[i]; q.tauH = m(x, v[2 + q.th], (x > 0 ? 1.6 : 2.4) * (i ? a.hs : 1), 14); });
  (able ? [s, l] : [s]).forEach((q, i) => { q.tauK = m(q.tauK + 2.5 * M * y[2 + 2 * i], -(v[2 + q.th] - v[2 + q.sh]), 3, 18); q.tauA = max(-1.8 * M * a.strength, min(.5 * M, q.tauA + 1.2 * M * y[3 + 2 * i])); }); }; }
// ---- clairvoyant: straight lines between knots, 16 numbers per side (able body 22)
const openLeg = p => (a, u) => [lerp(p, 0, 8, u), lerp(p, 8, 8, u)], openBody = p => (a, u) => [lerp(p, 0, 5, u), lerp(p, 5, 5, u), lerp(p, 10, 3, u), lerp(p, 13, 3, u), ...(p.length > 16 ? [lerp(p, 16, 3, u), lerp(p, 19, 3, u)] : [])];
const COND = {
  luck: [16, (td, o) => p => legSide(td, DEVICE, 5, 0, openLeg(p))], leg: [16, (td, o) => p => legSide(td, DEVICE, 150, 0, openLeg(p))], limits: [16, (td, o) => p => legSide(td, 0, 300, 3, openLeg(p))],
  body: [16, (td, o) => p => bodySide(td, o.delay, openBody(p))], ablebody: [22, (td, o) => p => bodySide(td, o.delay, openBody(p), true)],
  both: [32, (td, o) => p => { const A = legSide(td, DEVICE, 150, 0, openLeg(p.slice(0, 16))), B = bodySide(td, o.delay, openBody(p.slice(16))); return a => { A(a); B(a); }; }] };
for (const L of [25, 50, 100, 200]) COND['lead' + L] = [16, (td, o) => p => legSide(td, DEVICE - L / 1000, 150, 0, openLeg(p))];
// ---- causal: torque = weights times signals as they were a delay ago; nothing before the leg or body can have noticed (or been told of) the event
function late(d) { const B = [], n = max(1, Math.round(d * 1000)); return x => { B.push(x); return B.length > n ? B.shift() : B[0]; }; }
const own = a => { const l = a.legs[1], q = a.q, v = a.v; return [1, l.kn - .3, l.knv / 5, 2 * q[2 + l.sh], v[2 + l.sh] / 5, l.load - .5]; };
const bodyState = (a, sp) => [4 * a.q[3], a.v[3] / 2, 3 * (a.v[0] - sp)];       // trunk lean, trunk rate, pelvis speed error
const dot = (p, a, f) => { let z = 0; for (let i = 0; i < f.length; i++) z += p[a + i] * f[i]; return z; };
const POL = {
  own: [12, 0, false], own100: [12, 100, false], ownbody: [18, 0, true], ownbody100: [18, 100, true], body: [18] };
function policy(name, td, o) { const [D, L, bs] = POL[name]; if (name === 'body') return p => { const d = late(o.delay); return bodySide(td, o.delay, a => { const [A, B] = a.legs, q = a.q, b = bodyState(a, o.speed), f = d([[1, ...b, 2 * q[2 + A.th]], [1, ...b, 2 * q[2 + B.th]], [1, b[0], b[2], A.kn - .3], [1, b[0], b[2], 2 * q[2 + A.sh]]]); return [dot(p, 0, f[0]), dot(p, 5, f[1]), dot(p, 10, f[2]), dot(p, 14, f[3])]; }); };
  return p => { const d = late(HEAR), n = D / 2; return legSide(td, DEVICE - L / 1000, 150, 0, a => { const f = d(bs ? [...own(a), ...bodyState(a, o.speed)] : own(a)); return [dot(p, 0, f), dot(p, n, f)]; }); }; }
// ---- small separable CMA-ES in the box [-1,1], same settings for everybody; starts from "add nothing"
function search(D, evals, r, f) {
  const gs = () => { let u = 0; while (!u) u = r(); return sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * r()); };
  const lam = 12, mu = 6; let w = Array.from({ length: mu }, (_, i) => Math.log(6.5) - Math.log(i + 1)); const sw = w.reduce((a, b) => a + b); w = w.map(x => x / sw); const me = 1 / w.reduce((a, b) => a + b * b, 0);
  const cc = 4 / (D + 4), cs = (me + 2) / (D + me + 3), c1 = 2 / ((D + 1.3) ** 2 + me) * (D + 2) / 3, cm = min(1 - c1, 2 * (me - 2 + 1 / me) / ((D + 2) ** 2 + me) * (D + 2) / 3), ds = 1 + cs, chi = sqrt(D) * (1 - 1 / (4 * D));
  let m = new Array(D).fill(0), sg = .4, C = new Array(D).fill(1), pc = new Array(D).fill(0), ps = new Array(D).fill(0), n = 0, best = 1e9, bx = m;
  while (n < evals) { const P = []; for (let k = 0; k < lam && n < evals; k++) { const x = m.map((y, i) => lim1(y + sg * sqrt(C[i]) * gs())); const c = f(x); n++; if (c === true) return { x, n, bx: x, best: 0 }; if (c < best) { best = c; bx = x; } P.push([c, x]); }
    if (P.length < lam) break; P.sort((a, b) => a[0] - b[0]); const y = m.map((_, i) => { let z = 0; for (let k = 0; k < mu; k++) z += w[k] * (P[k][1][i] - m[i]); return z / sg; }), m0 = m, s0 = sg;
    m = m.map((z, i) => z + sg * y[i]); ps = ps.map((z, i) => (1 - cs) * z + sqrt(cs * (2 - cs) * me) * y[i] / sqrt(C[i])); pc = pc.map((z, i) => (1 - cc) * z + sqrt(cc * (2 - cc) * me) * y[i]);
    C = C.map((z, i) => { let q = 0; for (let k = 0; k < mu; k++) q += w[k] * ((P[k][1][i] - m0[i]) / s0) ** 2; return max(1e-4, (1 - c1 - cm) * z + c1 * pc[i] ** 2 + cm * q); }); sg = min(1, sg * exp(cs / ds * (Math.hypot(...ps) / chi - 1))); }
  return { x: null, n, best, bx }; }
function rescue(m, o, name, sd, evals = EVALS) {
  const { w, snap, td, e } = m, r = rng(sd), r2 = rng(sd ^ 0x5bd1e995), [D, F] = COND[name], mk = F(td, o); let near = 0, first = 0, k = 0, bestT = 0;
  const g = search(D, evals, r, p => { k++; const z = end(w, snap, td, e, mk(p)); bestT = max(bestT, z.t); if (!z.ok) return z.fell ? 20 - z.t : 5 + z.err; if (!first) first = k;
    let a = 0, bad = 0; for (let i = 0; i < 4 && bad < 2; i++) end(w, snap, td, vary(e, r2), mk(p)).ok ? a++ : bad++; if (bad > 1) { near++; return 4 - a / 4; }
    a = bad = 0; for (let i = 0; i < 8 && bad < 3; i++) end(w, snap, td, vary(e, r2), mk(p)).ok ? a++ : bad++; if (bad > 2) { near++; return 3 - a / 8; } return true; });
  const res = { ok: !!g.x, evals: g.n, first, near, bestT: +bestT.toFixed(2) }; if (g.x) { res.p = g.x.map(x => +x.toFixed(4)); if (e.x !== undefined) res.avoided = !end(w, snap, td, e, mk(g.x)).hit; } return res; }
// ---- make a case and say what kind it is
function make(c) {
  const w = mkW(c.o), r = w.raw; hook = null; let td, e;
  if (c.st > 1) { while (r.t < c.t - PRE) r.tick(); td = c.t; e = { F: c.F, t: td }; }
  else { while (r.t < c.t) r.tick(); w.trip({ side: c.st ? 'sound' : 'prosthetic', at: c.at }); while (!r.obst.length && r.t < c.t + 3) { r.tick(); if (w.state().cause) return { skip: 'fell before' }; } if (!r.obst.length) return { skip: 'no trip' };
    const b = r.obst[0]; td = r.t; e = { x: b.x, h: b.h, leg: b.leg }; return finish(c, { td, e }); }   // a fresh walker, not reset(): reset leaves the struck-foot flag set
  return finish(c, { td, e }); }
function finish(c, { td, e }) { const { w, snap } = rebuild({ o: c.o, td, e });
  if (w.state().cause) return { skip: 'fell before' }; const M = { w, snap, td, e };
  if (!end(w, snap, td, null, null).ok) return { skip: 'would not have walked on anyway' };
  const z = end(w, snap, td, e, null); if (e.x !== undefined && !z.fell && !z.hit) return { skip: 'the replayed foot missed the obstacle' };
  return { ...M, base: z }; }
function robust(m, i) { const q = rng(i * 7919 + 13); let f = 0, a = 0; for (let k = 0; k < 8; k++) { const y = end(m.w, m.snap, m.td, vary(m.e, q), null); if (y.fell) f++; if (y.ok) a++; } m.falls8 = f; m.ok8 = a; return m.base.fell && f >= 7; }
const file = n => `${dir}/${n}.jsonl`, read = n => fs.existsSync(file(n)) ? fs.readFileSync(file(n), 'utf8').trim().split('\n').filter(Boolean).map(l => JSON.parse(l)) : [], log = (n, x) => fs.appendFileSync(file(n), JSON.stringify(x) + '\n'), mine = k => k % +parts === +part;
const pack = m => ({ td: m.td, e: m.e, base: m.base, falls8: m.falls8, ok8: m.ok8 }), stamp = () => process.cpuUsage().user / 1e6;
// the list of cases is made once per seed and shared, so the sample never depends on how many processes ran
function cases(tag, seed, nFall, nStand) { let L = read(tag); if (L.some(x => x.end)) return L; if (+part) { throw Error('make the case list first: part 0 of mode cases'); } fs.rmSync(file(tag), { force: true });
  for (let st = 0; st < 4; st++) { let a = 0, b = 0; for (let i = 0; i < 400 && (a < nFall || b < nStand && i < 40); i++) { const c = draw(seed, st, i), m = make(c); if (m.skip) { log(tag, { ...c, skip: m.skip }); continue; } const R = robust(m, i), kind = R ? 'fall' : m.ok8 === 8 && m.base.ok ? 'stood' : 'coin toss', use = R ? a++ < nFall : kind === 'stood' ? b++ < nStand : false; log(tag, { ...c, ...pack(m), kind, use }); } } log(tag, { end: true }); return read(tag); }
function rebuild(c) { const w = mkW(c.o); hook = null; while (w.raw.t < c.td - PRE) w.raw.tick(); return { w, snap: w.snap(), td: c.td, e: c.e }; }
if (mode === 'cases') { cases('cases', SEED, PER, 6); cases('train', SEED + 1, NTRAIN, 0); }
if (mode === 'gate') { const seen = new Set(read('gate').map(x => x.who + x.i)); let k = 0;     // the published rig: 12.5 cm by 7.5 cm block, users at 0.8 m/s, able people at 1.1
  for (let i = 0; i < NGATE; i++) for (const who of ['able', 'passive', 'powered']) { if (!mine(k++) || seen.has(who + i)) continue; const c = draw(SEED + 2, i % 2, i, { limb: who, speed: who === 'able' ? 1.1 : .8 }), m = make(c), x = { who, i, side: STRATA[c.st], at: c.at, skip: m.skip, base: m.base };
    if (who === 'able' && m.base && !m.base.ok) { x.ceiling = rescue(m, c.o, 'ablebody', SEED + i * 131); if (!x.ceiling.ok) x.ceiling2 = rescue(m, c.o, 'ablebody', SEED + i * 131 + 7); } log('gate', x); } }
if (mode === 'slow') { const seen = new Set(read('gate_slow').map(x => x.i)); for (let i = 0; i < NGATE; i++) { if (!mine(i) || seen.has(i)) continue;   // the same able people and trips as the gate, at the users' 0.8 m/s; no search
    const c = draw(SEED + 2, i % 2, i, { limb: 'able', speed: .8 }), m = make(c); log('gate_slow', { who: 'able', i, side: STRATA[c.st], at: c.at, skip: m.skip, base: m.base }); } }
if (mode === 'ceiling') { const seen = new Set(read('ceiling').map(x => x.st + ':' + x.i)), A = [0, 1, 2, 3].map(s => read('cases').filter(x => x.kind === 'fall' && x.use && x.st === s)); let k = 0;
  for (let j = 0; j < PER; j++) for (let s = 0; s < 4; s++) { const c = A[s][j]; if (!c || !mine(k++) || seen.has(s + ':' + c.i)) continue; const t0 = stamp(), m = rebuild(c), R = {}, go = (name, key = name, ev) => R[key] = rescue(m, c.o, name, (SEED * 31 + s * 977 + c.i * 131071 + (Object.keys(R).length + 1) * 8191) | 0, ev);
    const again = end(m.w, m.snap, m.td, m.e, null).t === c.base.t; go('luck'); go('leg'); go('body'); if (!R.body.ok) go('body', 'body2');
    if (!R.leg.ok) { go('leg', 'leg2'); for (const n of ['lead25', 'lead50', 'lead100', 'lead200', 'limits']) go(n); if (!R.leg2.ok && !R.body.ok && !R.body2.ok) go('both', 'both', 2 * EVALS); }
    const tw = make({ ...c, o: { ...c.o, limb: 'able' } }), twin = tw.skip || (tw.base.ok ? 'survived' : 'fell');   // AMENDMENT-1, rule 4: the able twin
    log('ceiling', { st: s, i: c.i, twin, at: c.at, stratum: STRATA[s], replayExact: again, R, cpu: +(stamp() - t0).toFixed(1) }); } }
if (mode === 'train') { const seen = new Set(read('policy').map(x => x.st + x.name)); let k = 0;
  for (const name of ['own', 'body', 'ownbody', 'own100', 'ownbody100']) for (let s = 0; s < 4; s++) { if (!mine(k++) || seen.has(s + name)) continue; const t0 = stamp(), T = read('train').filter(x => x.st === s && x.kind === 'fall' && x.use).map(c => [c, rebuild(c)]); let top = 0;
    const g = search(POL[name][0], EVALS, rng(SEED + s * 17 + 5), p => { let z = 0, n = 0; for (const [c, m] of T) { const y = end(m.w, m.snap, m.td, m.e, policy(name, m.td, c.o)(p)); if (y.ok) n++; else z += 1 + (10 - y.t) / 10; } top = max(top, n); return z / T.length; }); log('policy', { st: s, name, n: T.length, trainSaved: top, cost: g.best, p: g.bx, cpu: +(stamp() - t0).toFixed(1) }); } }
if (mode === 'test') { fs.rmSync(file('test' + part), { force: true }); const C = read('cases').filter(x => x.use); C.forEach((c, j) => { if (!mine(j)) return; const m = rebuild(c), out = {}; for (const P of read('policy')) if (P.st === c.st) { const act = policy(P.name, m.td, c.o), y = end(m.w, m.snap, m.td, m.e, act(P.p)); out[P.name] = y.ok ? 1 : 0; } log('test' + part, { st: c.st, i: c.i, kind: c.kind, out }); }); }
if (mode === 'able190') { const seen = new Set(read('able190').map(x => x.i)); for (let i = 0; i < 190; i++) { if (!mine(i) || seen.has(i)) continue;   // AMENDMENT-1, rule 2: as many fresh trips as the people had
    const c = draw(7311, i % 2, i, { limb: 'able', speed: 1.1 }), m = make(c); log('able190', { i, side: STRATA[c.st], at: c.at, skip: m.skip, base: m.base }); } }
if (mode === 'poses') { // node run.mjs <commit> poses : the able fall nearest mid-swing (50%) that the clairvoyant body saves, both endings, for draw.mjs
  const x = read('gate').filter(x => x.who === 'able' && x.ceiling?.ok).sort((a, b) => abs(a.at - .5) - abs(b.at - .5))[0], c = draw(SEED + 2, x.i % 2, x.i, { limb: 'able', speed: 1.1 }), m = make(c), o = {};
  for (const [name, act] of [['own', null], ['found', COND.ablebody[1](m.td, c.o)(x.ceiling.p)]]) { const w = m.w, r = w.raw; w.load(m.snap); hook = act; w.addObstacle(m.e.x, m.e.h, .125, m.e.leg); const F = []; let k = 0; while (r.t - m.td < 5) { if (k++ % 100 === 0) F.push([+(r.t - m.td).toFixed(3), ...[...r.q].map(z => +z.toFixed(4))]); r.tick(); } o[name] = F; }
  fs.writeFileSync('poses.json', JSON.stringify({ walker: commit, person: x.i, swing: x.at, side: x.side, leg: m.e.leg, block: { x: m.e.x, h: m.e.h, w: .125 }, order: 't, hip x, hip z, then absolute angles: pelvis, trunk, thigh 0, shank 0, foot 0, thigh 1, shank 1, foot 1, upper arm 0, forearm 0, upper arm 1, forearm 1', dims: m.w.dims, person_options: c.o, ...o })); console.log(x.i, x.at, x.base, o.own.length); }
export { rng, draw, search, COND, mkW, createWalker, setHook, STRATA, dir, SEED, part, parts, commit, mode };
function setHook(f) { hook = f; }
