// What can come and what can go in, for whatever a visitor has done so far. Every answer rests on page/build/ways.py's list, which rests on the order records and the solids. No part is named here.
export class Order {
  constructor(o) {
    this.o = o; this.benches = o.benches; this.done = {}; this.chain = {}; this.home = new Map(); this.parent = {};      // home: piece -> [bench, unit] where it is a piece by itself
    for (const [b, B] of Object.entries(o.benches)) {
      const c = B.units.map(() => []); B.events.forEach((e, i) => { e.i = i; for (const u of e.units) c[u].push(i); }); this.chain[b] = c; this.done[b] = c.map(x => x.length);
      B.units.forEach((u, i) => { if (u.bench) this.parent[u.bench] = [b, i]; else for (const p of u.pieces) (this.lists ||= new Map()).set(p, [...(this.lists.get(p) || []), [b, i]]); });
    }
    const deep = b => b === 'leg' ? 0 : 1 + deep(this.parent[b][0]); for (const [p, l] of this.lists) this.home.set(p, l.sort((x, y) => deep(y[0]) - deep(x[0]))[0]);      // a bench that swings into the leg gives its pieces to the leg one by one as well: at home a piece is where it was first put in
    for (const B of Object.values(o.benches)) { const here = new Set(); for (const e of B.events) { if (e.kind === 'arrive' && !e.units.some(v => B.units[v].touch.some(w => here.has(w)))) e.loose = true; for (const v of e.units) here.add(v); } }      // the record itself lays it down where nothing touches it yet
    this.y = Array.from({length: o.pieces}, (_, i) => o.blocks.places[12 * i + 7]); this.kindOf = new Int32Array(o.pieces); o.kinds.forEach((k, i) => this.kindOf.fill(i, o.first[i], o.first[i] + k.n));
  }
  units(b) { return this.benches[b].units; }
  inside(b, u) { return this.done[b][u] > 0; }
  whole(b) { return this.done[b].every((d, u) => d === this.chain[b][u].length); }
  // what is really missing, down to the last bench; and which recorded mistakes that amounts to. rest: missing pieces no record speaks of
  gone() { const has = new Uint8Array(this.o.pieces), put = (b, only) => this.units(b).forEach((u, i) => { if (!this.inside(b, i)) return; if (u.bench) put(u.bench, new Set(only ? u.pieces.filter(p => only.has(p)) : u.pieces)); else for (const p of u.pieces) if ((!only || only.has(p)) && this.built(p, b)) has[p] = 1; }); put('leg', null); const out = []; for (let p = 0; p < has.length; p++) if (!has[p]) out.push(p); return out; }
  built(p, b) { let [c, u] = this.home.get(p); while (c !== b) { if (!this.inside(c, u)) return false; if (!this.parent[c]) return true; [c, u] = this.parent[c]; } return true; }      // is it there on every bench below this one
  complete() { return Object.keys(this.benches).every(b => this.whole(b)); }
  kindAt(key) { return this.o.kinds.findIndex(k => k.key === key); }
  side(p) { const k = this.kindOf[p], a = this.o.first[k], L = [...Array(this.o.kinds[k].n)].map((_, j) => a + j).sort((p, q) => this.y[q] - this.y[p]); return p === L[0] ? 'left' : p === L[L.length - 1] ? 'right' : ''; }
  faults(list) {
    const by = new Map(), out = []; for (const p of this.gone()) { const k = this.o.kinds[this.kindOf[p]].key; by.has(k) ? by.get(k).push(p) : by.set(k, [p]); }
    for (const m of list.filter(m => m.out).sort((a, b) => Object.keys(b.out).length - Object.keys(a.out).length)) if (Object.entries(m.out).every(([k, n]) => by.get(k)?.length === n) && (!m.side || this.side(by.get(m.part)[0]) === m.side)) { out.push({m, pieces: Object.keys(m.out).flatMap(k => by.get(k))}); for (const k in m.out) by.delete(k); }
    return {list: out, rest: [...by.values()].flat()};
  }
  leave(m) { const l = Object.entries(m.out).flatMap(([k, n]) => { const i = this.kindAt(k), a = [...Array(this.o.kinds[i].n)].map((_, j) => this.o.first[i] + j); return (m.side ? a.filter(p => this.side(p) === m.side) : a).slice(0, n); }).map(p => this.home.get(p)); for (const [b, u] of l) this.done[b][u] = 0; return l; }
  home_(b, u) { return this.done[b][u] === this.chain[b][u].length; }
  all(b) { this.done[b] = this.chain[b].map(c => c.length); }
  pose(b, u) { const d = this.done[b][u]; return d ? this.units(b)[u].poses[d - 1] : null; }
  unitOf(b, piece) { return this.units(b).findIndex(u => u.has ? u.has.has(piece) : (u.has = new Set(u.pieces)).has(piece)); }
  // the next stretch of a piece's way out (back) or in: which event, and what keeps it from happening
  look(b, u, out) {
    const D = this.done[b], C = this.chain[b], n = out ? D[u] - 1 : D[u]; if (n < 0 || n >= C[u].length) return null;
    const e = this.benches[b].events[C[u][n]], r = {e, hit: [], on: [], unsure: [], first: [], bare: false};
    for (const v of e.units) { const m = C[v].indexOf(e.i); if (out ? D[v] - 1 !== m : D[v] !== m) r.first.push(v); }
    for (const [v, k] of e.hit || []) if (D[v] - 1 === k && !r.hit.includes(v)) r.hit.push(v);
    for (const [v, how] of e.on || []) if (D[v] > 0 && !r.hit.includes(v)) r.on.push([v, how]);
    for (const v of e.near || []) if (D[v] > 0) r.unsure.push(v); for (const [v, k] of e.gap || []) if (D[v] - 1 === k && !r.unsure.includes(v)) r.unsure.push(v);
    if (!out && e.kind === 'arrive' && !e.loose) { const some = D.some((d, v) => d > 0 && !e.units.includes(v)); r.bare = some && !e.units.some(v => { const t = this.units(b)[v].touch; return !t.length || t.some(w => D[w] > 0 && !e.units.includes(w)); }); }
    r.ok = !r.first.length && !r.hit.length && !r.on.length && !r.unsure.length && !r.bare; return r;
  }
  // as far as it goes: a piece that slid or swung into its place goes back the same way before it comes out
  go(b, u, out, dry = false) {
    const steps = [], D = this.done[b], was = dry ? D.slice() : null; let stop = null;
    for (;;) { const r = this.look(b, u, out); if (!r) break; if (!r.ok) { stop = r; break; } for (const v of r.e.units) D[v] += out ? -1 : 1; steps.push(r.e); }
    if (out && D[u] && steps.length) {                               // it does not come out yet: it gives way only as far as the recorded order lets it before what holds it has moved; farther, the two would lock each other for good
      const C = this.chain[b], last = Math.max(-1, ...this.blockers(stop).filter(v => D[v]).map(v => C[v][D[v] - 1])); while (steps.length && steps[steps.length - 1].i < last) { const e = steps.pop(); for (const v of e.units) D[v] += 1; }
    }
    const at = D[u]; if (dry) for (let k = 0; k < D.length; k++) D[k] = was[k]; return {steps, stop, out: at === 0, in: at === this.chain[b][u].length};
  }
  // Is there still a way to take all of it apart from here? It is tried: whatever comes comes, the last first; what does not come gives way a little.
  loose(b) {
    const was = this.done[b].slice(), D = this.done[b], C = this.chain[b], late = () => D.map((d, u) => [d ? C[u][d - 1] : -1, u]).filter(q => q[0] >= 0).sort((x, y) => y[0] - x[0]).map(q => q[1]); let yes = false;
    for (;;) { let L = late(), some = false; if (!L.length) { yes = true; break; } for (const u of L) if (D[u] && this.go(b, u, true, true).out) { this.go(b, u, true); some = true; } if (some) continue; for (const u of late()) if (this.go(b, u, true, true).steps.length) { this.go(b, u, true); some = true; break; } if (!some) break; }
    this.done[b] = was; return yes;
  }
  // what a visitor may do: as far as it goes, but never into a state that nothing leads out of
  may(b, u, out) {
    const r = this.go(b, u, out, true); if (!r.steps.length || (out && r.out)) return r; const was = this.done[b].slice(); this.go(b, u, out); const ok = this.loose(b); this.done[b] = was; if (ok) return r;
    const e = r.steps[0], first = this.done[b].map((d, v) => v).filter(v => !r.steps.some(s => s.units.includes(v)) && this.done[b][v] < this.chain[b][v].length && this.chain[b][v][this.done[b][v]] < r.steps[r.steps.length - 1].i); return {steps: [], stop: out && r.stop ? r.stop : {e, hit: [], on: [], unsure: [], first: [], bare: false, trap: first.length ? first : []}, out: false, in: false};
  }
  can(b, u) { return this.go(b, u, true, true).out; }
  // the recorded order: the last event that is done, or the first that is not
  next(b, out) {
    const E = this.benches[b].events, D = this.done[b], C = this.chain[b], isDone = e => e.units.every(v => D[v] > C[v].indexOf(e.i));
    if (out) { for (let i = E.length - 1; i >= 0; i--) if (isDone(E[i])) return E[i]; } else for (const e of E) if (!isDone(e)) return e; return null;
  }
  turn(b, e, out) { for (const v of e.units) this.done[b][v] = this.chain[b][v].indexOf(e.i) + (out ? 0 : 1); }
  name(b, u) { const U = this.units(b)[u]; return U.bench || short(this.o.kinds[this.kindOf[U.pieces[0]]].name); }
  names(b, l) { const n = new Map(); for (const v of l) { const w = this.name(b, v), s = /^[A-Z][a-z]/.test(w) ? w[0].toLowerCase() + w.slice(1) : w; n.set(s, (n.get(s) || 0) + 1); } const a = [...n].map(([s, k]) => k > 1 ? `${k} \u00d7 ${s}` : s), many = l.length > 1; return [a.length > 3 ? `${a.slice(0, 2).join(', ')} and ${a.length - 2} more kinds` : a.length > 1 ? a.slice(0, -1).join(', ') + ' and ' + a[a.length - 1] : a[0], many];  }
  touches(b, e) { const l = (e.rub || []).map(x => x[0]); if (!l.length) return ''; return `On the drawing this touches ${this.names(b, l)[0]}; not solved yet.`; }
  say(b, u, r, out) {                                               // one plain sentence
    const N = l => this.names(b, l); if (r.trap) { const [t, m] = r.trap.length ? N(r.trap) : ['', false]; return `If it goes in now, it does not come out again.${t ? ` In the order that was worked out, ${t} ${m ? 'go' : 'goes'} in first.` : ''}`; }
    if (r.on.length && !out) { const [t, m] = N(r.on.map(x => x[0])); return `${cap(t)} ${m ? 'sit' : 'sits'} there already and ${m ? 'have' : 'has'} to wait until this is in.`; }
    if (r.on.length) { const how = r.on[0][1], l = r.on.filter(x => x[1] === how).map(x => x[0]), [t, m] = N(l); return `${cap(t)} ${m ? 'are' : 'is'} still ${{thread: 'screwed into it', press: 'pressed onto it', glue: 'glued to it', solder: 'soldered to it', weld: 'welded to it', moulded: 'moulded onto it'}[how]}.`; }
    if (r.hit.length) { const [t, m] = N(r.hit); return `${cap(t)} ${m ? 'are' : 'is'} in the way.`; }
    if (r.first.length) { const [t, m] = N(r.first); return out ? `${cap(t)} ${m ? 'have' : 'has'} to go back first.` : `${cap(t)} ${m ? 'have' : 'has'} to be there first.`; }
    if (r.unsure.length) { const [t, m] = N(r.unsure); return `Not known whether it ${out ? 'comes out' : 'goes in'} past ${t}. In the order that was worked out, ${out ? `${m ? 'they come' : 'that comes'} off first` : `it goes in before ${m ? 'them' : 'that'}`}.`; }
    if (r.bare) return 'Nothing is there yet to hold it.'; return '';
  }
  // much is in the way: what can come off now is named, not all of it
  first(b, r, free) { const [t, m] = this.names(b, free), n = r.hit.length; return `${n} ${n > 1 ? 'pieces are' : 'piece is'} in the way. ${cap(t)} can come off now.`; }
  blockers(r) { return [...new Set([...r.on.map(x => x[0]), ...r.hit, ...r.first, ...r.unsure])]; }
}
export const cap = s => s ? s[0].toUpperCase() + s.slice(1) : s;
export const short = s => { const [a, ...r] = s.split(/, | \(/); return r.length && /^(left|right|upper|lower|front|rear|top|bottom)\b/.test(r[0]) ? `${a}, ${r[0].split(' ')[0]}` : a.split(': ')[0] === a ? a : a; };
