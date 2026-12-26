// node making/recount/10.mjs OUT.json [seed] [trips] [record these, 1,2,3]   trips over a 7.5 cm block on the powered leg, counted anew. (number 10)
// The engine and its network are the walker's own; that part is not independent, a second one does not exist. What is mine: the people and trips of a seed nobody here has used, my own rule for a fall, and a recording of every millisecond that 10.py checks with its own equations.
// A fall, my rule: something other than a foot carries weight on the floor, or the hip comes lower than 0.62 of its standing height, within 12 s after the block is hit. Still walking, my rule: in the last 2 s he goes forward at 0.4 m/s or more.
import fs from 'fs'; import { createWalker } from '../../walker/src/index.js'; import { draw } from '../../walker/rig.mjs';
const [, , out = 'trips.json', seed = '27182', n = '100', rec = ''] = process.argv, KEPT = [509, 7301, 7302, 7303, 7311, 8401, 8402, 8403, 8411, 8412, 8413, 9101, 9102, 9103, 9104, 9105, 9106]; if (KEPT.includes(+seed)) throw Error('that seed is kept');
const want = rec.split(',').filter(Boolean).map(Number), rows = [], films = [];
for (let i = 0; i < +n; i++) {
  const c = draw(+seed, i % 2, i, { limb: 'powered', speed: .8, height: 1.8 }), w = createWalker({ person: c.o, limb: 'powered' }), A = w.core.arrays, u = A.u, X = w.core.ix, H = w.dims.hipHeight, film = want.includes(i) ? { trip: i, m: [...A.m], I: [...A.I], ca: [...A.ca], cb: [...A.cb], att: [...A.att], par: [...A.PAR], jp: [...A.JP], jc: [...A.JC], q: [], v: [], tau: [], Q: [], px: [], pz: [], fx: [], fz: [], acc: [], bf: [], bn: [], bx: [], bh: [], hit: null } : null;
  const row = { i, side: i % 2 ? 'sound foot' : 'machine foot', at: +c.at.toFixed(3), kg: +c.o.mass.toFixed(1) }; let t = 0, hit = null, asked = false, down = null, low = null, x8 = null, before = false;
  while (t < 30000) {
    if (!asked && t >= c.t * 1000) { asked = true; w.trip({ side: i % 2 ? 'sound' : 'prosthetic', at: c.at }); }
    if (film) { film.q.push([...A.q]); film.v.push([...A.v]); }
    w.tick(); t++;
    if (film) { film.tau.push([...A.TAU]); film.Q.push([...A.Q]); film.px.push([...A.PX]); film.pz.push([...A.PZ]); film.fx.push([...A.PFX]); film.fz.push([...A.PFZ]); film.acc.push([...A.acc]); film.bf.push([...A.BF]); film.bn.push([...A.BN]); film.bx.push([...A.BX]); film.bh.push([...A.BH]); }
    if (hit === null && asked && u[X.TTRIP] > 0) { hit = t; if (film) film.hit = t; }
    let other = 0; for (let k = 6; k < A.PFZ.length; k++) other += A.PFZ[k]; if (down === null && (other > 5 || A.q[1] < .62 * H)) { down = t; if (hit === null) before = true; low = A.q[1] < .62 * H ? 'hip low' : 'body on the floor'; }
    if (hit !== null && t === hit + 10000) x8 = A.q[0]; if (hit !== null && t >= hit + 12000) break; if (down !== null && t > down + (film ? 100 : 0)) break; if (hit === null && asked && t > c.t * 1000 + 4000) break;
  }
  Object.assign(row, { hit_s: hit && hit / 1000, fell_s: down === null ? null : +((down - (hit ?? down)) / 1000).toFixed(2), how: low, engine_says_fallen: w.fallen, end_speed: x8 === null ? null : +((A.q[0] - x8) / 2).toFixed(2), before_the_block: before, never_hit: hit === null });
  rows.push(row); if (film) films.push(film);
}
const fell = rows.filter(r => r.fell_s !== null), up = rows.filter(r => r.fell_s === null && !r.never_hit), slow = up.filter(r => r.end_speed < .4);
const sum = { seed: +seed, trips: rows.length, fell: fell.length, never_hit: rows.filter(r => r.never_hit).length, stayed_up: up.length, stayed_up_but_no_longer_walking: slow.length, disagree_with_engine: rows.filter(r => (r.fell_s !== null) !== r.engine_says_fallen).length, falls: fell, slow };
fs.writeFileSync(out, JSON.stringify({ ...sum, rows, films })); console.log(JSON.stringify(sum));
