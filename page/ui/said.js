// What stands behind a word. A number carries where it comes from (measured, published, calculated, assumed, and by what), a reason how it was tested; build/said.mjs decides what may be shown at all.
// v = what a pack holds: words, or {t: words, n: place in the list of sources, w: [how tested, what was seen, by what, 1 if written afterwards]}; null = left out
import {cap} from './order.js';
let list = []; export const sources = l => { list = l; }, from = n => list[n], words = v => !v ? '' : typeof v === 'string' ? v : v.t;
const el = (t, x) => { const e = document.createElement(t); e.textContent = x; return e; };
export const small = x => { const p = el('p', x); p.className = 'small'; return p; };
export const link = (to, t) => { if (POST) return el('span', to.replace(/^https?:\/\/(www\.)?/, '')); const a = el('a', t || to.replace(/^https?:\/\/(www\.)?/, '').replace(/^([^/]+\/.{18}).{8,}$/, '$1\u2026')); a.href = to; a.target = '_blank'; a.rel = 'noopener noreferrer'; return a; };
export const mark = (e, f) => { if (f) { e.dataset.n = f[0]; e.dataset.by = f[1] || f[2]; if (f[2]) e.dataset.link = f[2]; else delete e.dataset.link; } else for (const k of ['n', 'by', 'link']) delete e.dataset[k]; return e; };
export const put = (e, v, f) => { delete e.dataset.why; e.textContent = cap(words(v)); mark(e, v && v.n !== undefined ? from(v.n) : f); if (v && v.w) e.dataset.why = v.w[0]; return e; };
// where a number comes from, in one line
export const line = f => { const p = small(`${f[0]}${f[1] ? ': ' + f[1] : ''}${/([.\u2026]| at)$/.test(f[1] || '') ? ' ' : '. '}`); p.dataset.src = f[1] || f[2]; mark(p, f); if (f[2]) p.append(link(f[2])); return p; };
// how a reason was tested, and whether it was there before the part
export const tested = v => { if (!v || !v.w) return ''; const [how, saw, by, after] = v.w, p = small(how === 'source' ? 'Its source says so: ' : `Tested, the cause taken out of our own model: ${saw.replace(/([^.])$/, '$1.')} `); p.dataset.why = how; mark(p, ['Calculated', by]); p.dataset.src = by; if (how === 'source') { p.append(`${saw.replace(/([^.])$/, '$1.')} `, link(by)); mark(p, ['Published', 'read there', by]); } else p.append(by); if (after) p.append(' This reason was written after the part was drawn.'); return p; };
// one tap away: every source that a number in these places has, each once
export function behind(...at) {
  const E = at.filter(Boolean).flatMap(e => [e, ...e.querySelectorAll('*')]), told = new Set(E.filter(e => e.dataset.src).map(e => e.dataset.src)), L = new Map(); for (const e of E) if (e.dataset.n && !told.has(e.dataset.by) && /\d/.test(e.textContent)) L.set([e.dataset.n, e.dataset.by, e.dataset.link].join('|'), [e.dataset.n, e.dataset.by, e.dataset.link]);
  if (!L.size) return ''; const d = el('details', ''); d.className = 'behind'; d.append(el('summary', L.size > 1 ? 'Where the numbers come from' : 'Where the number comes from'), ...[...L.values()].map(line)); return d;
}
