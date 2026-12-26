// The person on the leg, live. Same file in a browser and in node. Read walker/README.md first.
import { createCore } from './core.js'; import { fill, LEG, PERSON } from './leg.js'; import { makeNet } from './net.js'; import { NETS } from './nets.js'; import { applyMistakes } from './mistakes.js';
export { LEG, PERSON }; export { parameters, NOT_SHOWN } from './mistakes.js';
const deg = 180 / Math.PI, STEP = 20;                    // the networks decide every 20 ms
const KEEP = ['u', 'q', 'v', 'PX', 'PZ', 'PVX', 'PVZ', 'PFX', 'PFZ', 'PAX', 'PON', 'BX', 'BH', 'BW', 'BL', 'BON', 'BV', 'BF', 'BN', 'LP', 'TAU', 'ACT', 'ACTD', 'AH', 'AHD', 'HIST', 'S', 'C'];
const PART = ['soundHeel', 'soundBall', 'soundToe', 'prostheticHeel', 'prostheticBall', 'prostheticToe', 'soundKnee', 'prostheticKnee', 'seat', 'back', 'chest', 'shoulder', 'head', 'soundElbow', 'soundHand', 'prostheticElbow', 'prostheticHand'];

// Coming to a stop is not taught: he slows to 0.6 m/s, sets one foot in front (the machine's) and, once he has felt it land, holds this one posture, feet a stride apart. Seven fixed angles found by trying (check/stop_tune.mjs; of 24 finds that all stand, the one with the feet closest together), counted on other people (check/stop.mjs). Radians: lumbar, then thigh, knee, ankle of the sound leg behind and of the leg in front.
export const STAND = [-0.25, -0.307, -0.084, 0.258, 0.489, -0.48, -0.415];
export const holding = (A, HOLD = STAND) => ({ body: (ob, act) => { act.fill(0); act[0] = (HOLD[0] + .02) / A.ASC[0]; for (let i = 0; i < 2; i++) for (let j = 0; j < 3; j++) act[1 + 3 * i + j] = (HOLD[1 + 3 * i + j] - (j ? 0 : .03)) / A.ASC[1 + 3 * i + j]; }, device: (od, act) => { act.fill(0); act[0] = HOLD[5] / .4; act[1] = HOLD[6] / .25; } });
export function createWalker(opt = {}) {
  const limb = opt.limb || 'powered', person = { ...PERSON, ...opt.person }, leg = opt.leg || LEG, nets = opt.nets || NETS, core = createCore(), { arrays: A, ix: X } = core, { u, p, q, v } = A, pow = limb !== 'able';
  let mistakes = [], answers = [], phase0 = opt.phase ?? 0.12, brain = {}, k = 0, acum = 0, asked = person.speed, does = 'walk', goal = 'walk', calm = 0, halt = -1, landed = -1, trod = true;   // does: the networks in charge now; goal: what the person wants
  const load = name => { const n = nets[name + (pow ? '_powered' : '_able')]; if (!n && name === 'stand') return holding(A); if (!n) throw Error('no trained network ' + name + ' for ' + limb); return { body: makeNet(n.body), device: n.device ? makeNet(n.device) : null }; };
  const net = () => brain[does] ||= load(does);
  // what the person does next: walk, climb, stop, get up. Looked at every 20 ms.
  function plan() {
    if (u[X.STN] > 0 && goal !== 'stand') { const d = u[X.STX0] - q[0], past = q[0] - (u[X.STX0] + (u[X.STN] - 1) * u[X.STRUN]); if (does === 'walk' && d > 0 && d < 1.0) { does = 'stairs'; core.setMode(1, 0); } else if (does === 'stairs' && past > 0.35) { does = 'walk'; core.setMode(0, 0); } }
    if (goal === 'stand' && does === 'walk') { if (nets['stand' + (pow ? '_powered' : '_able')]) { does = 'stand'; core.setMode(2, 0); } else { const T = u[X.TIME], on = u[X.STANCE1] > .5; if (halt < 0) { halt = T; asked = .6; p[X.P_SPEED] = .6; core.setSpeed(.6); landed = -1; } if (T - halt > 2.5 && on && !trod && landed < 0) landed = T; trod = on; if (landed >= 0 && T - landed >= p[X.P_DELAY]) { does = 'stand'; core.setMode(2, 0); halt = -1; } } }
    if (goal === 'walk' && does === 'stand' && u[X.FALL] < 0.5 && nets['stand' + (pow ? '_powered' : '_able')]) {      // from the held posture he cannot walk on: not taught
      does = 'walk'; core.setMode(0, 0); }
    if (does === 'rise') { const up = q[1] - u[X.FLOORZ] > 0.93 * A.D[10] && Math.abs(q[3]) < 0.25 && Math.abs(u[X.COMV]) < 0.25; calm = up ? calm + 1 : 0; if (calm > 20) { does = 'stand'; core.setMode(2, 0); calm = 0; } } }
  const params = () => { fill(p, X, { ...person, speed: asked }, limb, leg); answers = pow ? applyMistakes(p, X, mistakes) : []; };
  function reset(o = {}) { if (o.phase !== undefined) phase0 = o.phase; if (o.speed) asked = o.speed; params(); core.setup(); u[X.MODE] = 0; u[X.STN] = 0; u[X.STAGE] = 0; does = goal = 'walk'; calm = 0; halt = -1; landed = -1; trod = true; if (o.standing) { core.beginStand(phase0); } else core.begin(phase0); warm(); k = 0; acum = 0; }
  function warm() { if (pow && leg.drive.start_C) { u[X.KTW] = leg.drive.start_C.knee; u[X.KTC] = leg.drive.start_C.knee; u[X.ATW] = leg.drive.start_C.ankle; u[X.ATC] = leg.drive.start_C.ankle; u[X.FRT] = leg.drive.start_C.frame ?? leg.drive.heat.air_C; } }
  function decide() { plan(); const n = net(); core.hear(); n.body(A.OB, A.ACT); if (pow) { A.ACT[5] = 0; A.ACT[6] = 0; n.device(A.OD, A.ACTD); } core.act(); }
  function tick() { if (k === 0) decide(); core.tick(); k = (k + 1) % STEP; }
  function snapshot() { const s = { k, asked, does, goal, calm, halt, landed, trod, person: { ...person }, limb, a: {} }; for (const n of KEEP) s.a[n] = A[n].slice(); return s; }
  function restore(s) { asked = s.asked; does = s.does; goal = s.goal; calm = s.calm; halt = s.halt; landed = s.landed; trod = s.trod; params(); core.setup(); for (const n of KEEP) A[n].set(s.a[n]); k = s.k; core.trig(); core.com(); return api; }
  const legState = i => { const j = 4 + 3 * i, l = q[j] - q[2], kn = q[j] - q[j + 1], an = q[j + 2] - q[j + 1], ab = 1 + 3 * i; return { hip: l, knee: kn, ankle: an, thigh: q[j], shank: q[j + 1], foot: q[j + 2], hipTorque: A.TAU[ab], kneeTorque: A.TAU[ab + 1], ankleTorque: -A.TAU[ab + 2], load: (A.PFZ[3 * i] + A.PFZ[3 * i + 1] + A.PFZ[3 * i + 2]) / (person.mass * 9.81), stance: u[X.STANCE0 + i] > 0.5 }; };
  const api = {
    core, person, limb, leg, get time() { return u[X.TIME]; }, get fallen() { return u[X.FALL] > 0.5; }, get mistakes() { return mistakes; }, get answers() { return answers; },      // for each mistake: 'acts', 'harmless' or 'not shown by this walker'
    
    dims: null, reset, snapshot, restore, tick,
    step(dt) { acum += Math.min(dt, 0.1); let n = 0; while (acum >= 0.001) { tick(); acum -= 0.001; n++; } return n; },
    run(s, stop) { const n = Math.round(s * 1000); for (let i = 0; i < n; i++) { tick(); if (stop && stop(api)) return i / 1000; } return s; },
    push(F, dur = 0.2, height = 1.1) { core.push(F, dur, height); }, stone(ahead = 0.8, h = 0.04, w = 0.09) { core.addBox(q[0] + ahead, h, w, -1); },
    trip(o = {}) { u[X.TRIPL] = o.side === 'sound' ? 0 : 1; u[X.TRIPAT] = o.at ?? 0.45; u[X.TRIPH] = o.height ?? 0.075; },
    setSpeed(x) { asked = Math.max(0.6, Math.min(1.35, x)); p[X.P_SPEED] = asked; if (does === 'walk') core.setSpeed(asked); },
    stop() { goal = 'stand'; }, walk() { goal = 'walk'; }, get does() { return u[X.DOWN] > 0.5 ? 'lies' : u[X.FALL] > 0.5 ? 'falls' : does; },
    stairs(o = {}) { u[X.STX0] = q[0] + (o.ahead ?? 2.5); u[X.STN] = o.steps ?? 6; u[X.STRUN] = o.run ?? 0.28; u[X.STRISE] = o.rise ?? 0.178; },
    getUp() { if (u[X.DOWN] < 0.5) return false; does = 'rise'; calm = 0; core.setMode(2, 1); return true; },
    cutPower() { if (u[X.POWER] > 0.5) { u[X.POWER] = 0; u[X.TCUT] = u[X.TIME]; } }, restorePower() { u[X.POWER] = 1; },
    setLeg(o = {}) { mistakes = o.mistakes || []; if (pow) { const keep = A.u.slice(); params(); core.setup(); A.u.set(keep); for (const n of ['KBROKE', 'ABROKE', 'KPB', 'APB', 'KBURN', 'ABURN', 'NUTGO']) u[X[n]] = 0; u[X.XK] = A.q[X.SHP + 2] - A.q[X.THP + 2]; u[X.VK] = A.v[X.SHP + 2] - A.v[X.THP + 2]; u[X.XM] = A.q[X.FTP + 2] - A.q[X.SHP + 2]; u[X.VM] = A.v[X.FTP + 2] - A.v[X.SHP + 2]; } return api; },
    pose() { const r = x => x * deg; return { root: [q[0], 0, q[1]], pelvis_tilt: r(-q[2]), trunk: r(q[2] - q[3]), head: Math.max(-45, Math.min(45, r(0.7 * q[3]))), hip_R: r(q[4] - q[2]), knee_R: r(q[4] - q[5]), ankle_R: r(q[6] - q[5]), hip_L: r(q[7] - q[2]), knee_L: r(q[7] - q[8]), ankle_L: r(q[9] - q[8]), shoulder_R: r(q[10] - q[3]), elbow_R: r(q[11] - q[10]), shoulder_L: r(q[12] - q[3]), elbow_L: r(q[13] - q[12]) }; },   // the names and signs of person/README.md; the leg is on the left
    state() { core.trig(); core.points(); const [s, r] = [0, 1].map(legState), arm = i => ({ shoulder: q[10 + 2 * i] - q[3], elbow: q[11 + 2 * i] - q[10 + 2 * i], upper: q[10 + 2 * i], fore: q[11 + 2 * i] });
      return { t: u[X.TIME], does: api.does, pose: api.pose(), pelvis: { x: q[0], z: q[1], pitch: -q[2], vx: v[0], vz: v[1] }, trunk: { pitch: -q[3], lumbar: -(q[3] - q[2]) }, com: { x: u[X.COMX], z: u[X.COMZ], vx: u[X.COMV] }, sound: s, prosthetic: r, arms: { sound: arm(0), prosthetic: arm(1) },
        phase: u[X.PH], status: u[X.DOWN] > 0.5 ? 'fallen' : u[X.FALL] > 0.5 ? 'falling' : u[X.TDIST] >= 0 && u[X.TIME] - u[X.TDIST] < 2 ? 'recovering' : { walk: 'walking', stairs: 'climbing', stand: 'standing', rise: 'getting up' }[does], tripped: u[X.TTRIP] >= 0 ? { t: u[X.TTRIP], side: u[X.TRIPPED] === 1 ? 'sound' : 'prosthetic', swing: u[X.TRIPSW] } : null,
        contacts: PART.map((part, i) => ({ part, x: A.PX[i], z: A.PZ[i], fx: A.PFX[i], fz: A.PFZ[i] })).filter(c => c.fz !== 0 || c.fx !== 0), obstacles: [0, 1, 2, 3].filter(b => A.BON[b] > 0.5).map(b => ({ x: A.BX[b], h: A.BH[b], w: A.BW[b], leg: A.BL[b] < 0 ? 'both' : A.BL[b] ? 'prosthetic' : 'sound' })),
        drive: pow ? { power: u[X.POWER] > 0.5, battery_W: u[X.PEL_W], energy_J: u[X.ENERGY], knee: { motor_Nm: u[X.MOTK], limit_Nm: u[X.CAPK], brake_Nm: u[X.BRKT], brake: u[X.BRKC], winding_C: u[X.KTW], can_C: u[X.KTC], broke: u[X.KBROKE] > 0.5, peak_N: u[X.FMAXK] }, ankle: { motor_Nm: -u[X.MOTA], limit_Nm: u[X.CAPA], winding_C: u[X.ATW], can_C: u[X.ATC], broke: u[X.ABROKE] > 0.5, peak_N: u[X.FMAXA] }, slipped_s: u[X.KSLIDE] } : null }; } };
  reset(opt); const D = A.D; api.dims = { thigh: D[0], shank: D[1], ankleHeight: D[2], heel: D[3], ball: D[4], toe: D[5], lumbar: D[6], shoulder: D[7], upperArm: D[8], forearm: D[9], hipHeight: D[10], headTop: 0.40 * person.height, neck: 0.25 * person.height };
  if (opt.mistakes) api.setLeg({ mistakes: opt.mistakes }); return api;
}

// ---- the walk must be fair: the same event, from the same instant, on this leg and on two sound legs
export const WATCH = 10, BACK = 0.25;                    // survived: ten seconds later upright and within 0.25 m/s of the asked speed (the rule of research/edge)
export function outcome(w, seconds = WATCH, limitMs = Infinity) { const X = w.core.ix, u = w.core.arrays.u, t0 = u[X.TIME], n0 = 1200; let av = 0, n = 0, end = Math.round(seconds * 1000); for (let i = 0; i < end; i++) { w.tick(); if (u[X.FALL] > 0.5) return { ok: false, fell: true, t: u[X.TIME] - t0 }; if (i >= end - n0 && i % 20 === 0) { av += u[X.COMV]; n++; } } const err = Math.abs(av / n - u[X.VD]); return { ok: err < BACK, fell: false, t: seconds, err }; }
const twinCache = new Map();
export function fairRun(w, event, o = {}) {              // event: { push: {F, dur, height} } | { trip: {side, at, height} } | { stone: {...} } | {}. w itself is not moved
  const snap = w.snapshot(), key = JSON.stringify([w.person, 'able']); let twin = twinCache.get(key); if (!twin) { const g = w.leg.geometry; twin = createWalker({ person: { ...w.person, kneeZ: g.knee_over_floor_m, ankleZ: g.ankle_over_floor_m }, limb: 'able' }); if (twinCache.size > 8) twinCache.clear(); twinCache.set(key, twin); }
  const go = (x, e) => { x.restore(snap); if (e.push) x.push(e.push.F, e.push.dur, e.push.height); if (e.trip) x.trip(e.trip); if (e.stone) x.stone(e.stone.ahead, e.stone.h, e.stone.w); return outcome(x, o.seconds); };
  const same = o.same || createWalker({ person: w.person, limb: w.limb, mistakes: w.mistakes }), leg = go(same, event), alone = leg.ok ? null : go(same, {}), sound = leg.ok ? null : go(twin, event), soundAlone = !sound || sound.ok ? null : go(twin, {});
  const verdict = leg.ok ? 'saved' : !alone.ok ? 'was falling already' : sound.ok ? 'the leg' : !soundAlone.ok ? 'cannot say' : 'not the leg';
  return { verdict, charged: verdict === 'the leg', leg, sound, alone, soundAlone }; }
