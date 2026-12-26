// What the page needs of the order records: names, places, benches and ways (records), and what is said of every kind and every step (texts), which goes through build/said.mjs.
import fs from 'fs'; import {MODS} from './solids.mjs';
const J = f => { if (!fs.existsSync(f)) throw new Error('MISSING: ' + f); return JSON.parse(fs.readFileSync(f)); };
export function records(root, kinds, ways, proof) {
  const R = Object.fromEntries(MODS.map(m => [m, J(`${root}/order/${m}.json`)])), all = Object.fromEntries(MODS.flatMap(m => J(`${root}/v2/out/${m}.json`).parts.map(p => [m + '/' + p.id, p]))), row = new Map(), seen = new Set(), at = new Map(kinds.map((k, i) => [k.key, i]));
  if (ways.kinds.join() !== Object.keys(all).join()) throw new Error('STALE: the ways were worked out for other lists than v2/out holds now; run the build again');
  for (const m of MODS) for (const s of R[m].steps) row.set(s.id, s);
  for (const b of Object.values(ways.benches)) for (const e of b.events) if (e.step) seen.add(e.step);
  for (const id of seen) if (!row.has(id)) throw new Error('no step ' + id);
  const K = ways.kinds.map((key, i) => { const p = all[key]; return {key, name: p.name, group: p.group, n: p.T.length, solid: at.has(key) ? at.get(key) : -1}; }), T = []; for (const key of ways.kinds) for (const t of all[key].T) T.push(...t.flat());
  const E = Object.values(ways.benches).flatMap(b => b.events), own = {steps: E.length, touch: E.filter(e => e.rub?.length).length}; own.open = E.filter(e => !e.rub?.length && (!e.known || e.gap?.length || e.near?.length)).length; own.good = own.steps - own.touch - own.open; own.by = 'page';
  // the proof of this very leg, when there is one (build/sources.mjs); else the page's own counts
  let counts = own; if (proof) { const T = Object.values(proof.sections || {}), sum = (...k) => k.reduce((s, x) => s + T.reduce((q, r) => q + (r[x] || 0), 0), 0);
    if (!T.length || !('proven' in T[0])) throw new Error('order/proof.json has no table of steps the page can read'); if (sum('pieces') !== ways.pieces) throw new Error(`order/proof.json counts ${sum('pieces')} pieces, the page ${ways.pieces}`);
    counts = {good: sum('proven', 'way found by the program'), first: sum('first on its bench'), open: sum(...[...new Set(T.flatMap(Object.keys))].filter(k => !['proven', 'way found by the program', 'first on its bench', 'refused', 'refusals', 'pieces', 'record'].includes(k))), touch: sum('refused'), by: 'proof'}; counts.steps = counts.good + counts.first + counts.open + counts.touch; }
  return {order: {counts, own, kinds: K, first: ways.first, pieces: ways.pieces, benches: ways.benches, wide: ways.wide_mm, floor: ways.floor, joints: ways.joints}, places: Float32Array.from(T)};
}
// read(m) = order/<m>.json of the leg on the page. A piece's numbers are its size: where that comes from stands in its row. How it is made and put in is our own choice where no source is named
export function texts(mods, benches, read, G) {
  const steps = {}, sheets = {}, row = new Map(), cap = t => t.replace(/^./, c => c.toUpperCase()), link = t => (/https?:\/\/\S+/.exec(t || '') || [''])[0].replace(/[),.;]+$/, '');
  for (const m of mods) {
    const R = read(m); for (const s of R.steps) row.set(s.id, [m, s]);
    sheets[m] = Object.fromEntries(Object.entries(R.kinds).map(([id, r]) => {
      const z = r.size || {}, f = z.from && [z.from, z.note || (z.from === 'assumed' ? `our own choice, as drawn (order/${m}.json)` : `order/${m}.json`), z.link], g = ['assumed', `our own choice; nobody has made one (order/${m}.json)`], k = `kind/${m}/${id}/`, w = `${m}: what it does`, made = [].concat(r.made || []).filter(x => !/^(none|no stock)$/.test(x)).map(x => G.say(null, x, link(x) ? ['published', x, link(x)] : g, `${m}: how it is made`)).filter(x => x !== null);
      return [id, {does: G.say(k + 'does', r.does, f, w), without: G.why(k + 'without', r.without, f, `${m}: what happens without it`, r.without && cap(r.without)), made, size: f ? {n: G.from(f)} : null}];
    }));
  }
  for (const b of Object.values(benches)) for (const e of b.events) if (e.step && !steps[e.step]) {
    const [m, s] = row.get(e.step) || []; if (!s) throw new Error('no step ' + e.step); const l = link(s.source), f = l ? ['published', s.source.replace(l, '').replace(/[\s:,(]+$/, '') || 'read there', l] : s.source ? ['assumed', `${s.source}; nobody has tried it`] : null, w = `${m}: why a step comes when it does`;
    steps[e.step] = {hand: G.say(null, [s.hand && cap(s.hand), s.tool?.name, s.torque_Nm && `${s.torque_Nm} Nm`].filter(Boolean).join(', '), f, `${m}: how it goes in`), why: G.why('step/' + e.step, s.why, f, w, s.why && cap(s.why))};
  }
  return {steps, sheets};
}
