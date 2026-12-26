// What the page may say. Two rules (v2/CREW.md, "Nothing false"), kept at one place and for every text that comes from a record:
//   a sentence that says WHY is shown only with its proof in making/why/*.json (format and list: making/why.py). Without it the line is left out; how many were stands once under Limits. If the words change, the proof falls
//   a number is shown only together with where it comes from: measured, published, calculated or assumed, and by what. Where a record does not say it, the sentence with the number is left out
// Nobody here judges a sentence. Reasons that making/why.py does not list yet (in making/*.json, in the mistakes' this_leg, in lines of how a piece is made, in faults.md, in the page's own words) are written into page/why.json, so that they can be tested too.
// What a text becomes: a plain string; null = left out; {t: words, n: where its numbers come from (place in the list FROM), w: [how it was tested, what was seen, link or script, 1 if written after the part was drawn]}
import fs from 'fs'; import {createHash} from 'crypto';
export const CLASS = {measured: 'Measured', published: 'Published', computed: 'Calculated', calculated: 'Calculated', assumed: 'Assumed'}, sign = t => createHash('sha1').update(t.split(/\s+/).filter(Boolean).join(' ')).digest('hex').slice(0, 10);
// names of things are no quantities: threads, alloys, papers, part names, files, links, the third of six
const NAMES = [/https?:\/\/\S+/g, /\b[\w./-]+\.(py|json|mjs|js|md|bin|h|brd|pdf|svg|csv)\b/g, /\b(NASA|ISO|DIN|EN|MIL|IPC|ASTM|SP|CC|BY|USB|CAN|IP)[- ]?[A-Z]*[- ]?\d[\w.,-]*/g, /\bM\d+(\.\d+)?( ?x ?\d*\.?\d+)*/g, /\b(7075|6061|6082|2024|52100|42CrMo4|51CrV4|1\.4\d{3}|30[14]L?|316L?|440C|17-4)\b(-T\d+)?/g, /\b[A-Za-z]+[-_.]?\d[\w.-]*/g, /\b(wire|step|pass|row|table|pages?|leaf|layer|storey|stage|side|cell|joint|figure|line|part|phase|number|no\.?|bench|entry|group|version|claim|ring|strip|holder|chapter|section|version|socket|loom|plug) \d+[a-z]?( (of|to|and) (the )?\d+)*/gi, /\b\d+(st|nd|rd|th)\b/g, /\b(January|February|March|April|May|June|July|August|September|October|November|December) \d{4}\b|\b\d{1,2} (January|February|March|April|May|June|July|August|September|October|November|December)( \d{4})?\b/g];
export const numbers = t => { for (const r of NAMES) t = t.replace(r, m => m.replace(/\d/g, 'x')); return t.match(/\d*[.,]?\d+/g) || []; };
// madeup: every reason counts as proven, with a made-up proof, to try the page out (page/build.mjs --madeup); never in a page that is shown
export function gate(repo, madeup) {
  const D = repo + '/making/why/', py = fs.readFileSync(repo + '/making/why.py', 'utf8').match(/WHY = re\.compile\(r"(.*)", re\.I\)/); if (!py) throw new Error('making/why.py no longer says what a reason looks like (WHY = ...)');
  const WHY = new RegExp(py[1], 'i'), P = Object.assign({}, ...(fs.existsSync(D) ? fs.readdirSync(D).filter(f => f.endsWith('.json')).sort().map(f => JSON.parse(fs.readFileSync(D + f))) : [])), FROM = [], at = new Map(), own = {}, seen = {shown: 0, not: 0, cut: 0, numbers: 0}, left = {};
  const from = f => { if (!f) return undefined; const [c, note, link] = f, by = (note || '').split(/(?<=[.;])\s+/).filter(s => !WHY.test(s)).join(' ').replace(/;$/, '') || (note && !link ? 'its record gives a reason that nobody has tested' : ''), name = CLASS[c]; if (!name) throw new Error(`where a number comes from is called "${c}"; it must be measured, published, calculated or assumed`); if (!by && !link) return undefined; const k = JSON.stringify([name, by || '', link || '']); if (!at.has(k)) { at.set(k, FROM.length); FROM.push(JSON.parse(k)); } return at.get(k); };
  const proof = (key, words) => { const p = P[key]; if (madeup) return ['taken out', 'MADE UP for a test', 'making/why.py', 1]; if (!p) return null; if (p.how === 'cut') return 'cut'; if (!['taken out', 'source'].includes(p.how) || !p.by || !p.saw || !['before', 'after'].includes(p.written) || p.words !== sign(words)) return null; if (p.how === 'source' && !/^https?:\/\//.test(p.by)) return null; return [p.how, p.saw.replace(/ \/\/ /g, '; ').replace(/_/g, ' '), p.by, p.written === 'after' ? 1 : 0]; };
  const note = (key, words, where) => { if (!key.startsWith('page/')) return; own[key] = {words, where}; };
  const count = (r, where) => { if (r === 'cut') seen.cut++; else if (r) seen.shown++; else { seen.not++; left[where] = (left[where] || 0) + 1; } return r; };
  // a whole text with its numbers
  const dress = (t, f, more) => { const o = {t, ...more}; if (numbers(t).length) { const n = from(f); if (n === undefined) { seen.numbers++; o.t = t.split(/(?<=[.;?!])\s+(?=[A-Z(])/).filter(s => !numbers(s).length).join(' '); if (!o.t) return null; } else o.n = n; } return Object.keys(o).length === 1 ? o.t : o; };
  const G = {
    WHY, FROM, seen, left, from,
    // a text that is a reason as a whole. key as in making/why.py, or null: then it gets one of the page's own. shown = the words the visitor reads when they differ from the record's (a script's name taken out)
    why(key, words, f, where, shown = words) { if (!words) return null; key ||= 'page/' + sign(words); note(key, words, where); const p = count(proof(key, words), where); return p && p !== 'cut' ? dress(shown, f, {w: p}) : null; },
    // a text that may hold a reason: with a key of making/why.py the proof is for all of it, else each sentence stands for itself. Sentences without a reason stay
    say(key, words, f, where) {
      if (!words) return null; if (!WHY.test(words)) return dress(words, f); if (key) { const p = proof(key, words); if (p && p !== 'cut') { count(p, where); return dress(words, f, {w: p}); } }
      const keep = [], W = []; if (key) count(proof(key, words), where); for (const s of words.split(/(?<=[.;?!])\s+(?=[A-Z(])/)) { if (!WHY.test(s)) { keep.push(s); continue; } if (key) continue; const k = 'page/' + sign(s); note(k, s, where); const p = count(proof(k, s), where); if (p && p !== 'cut') { keep.push(s); W.push(p); } }
      return keep.length ? dress(keep.join(' '), f, W.length ? {w: W[0]} : {}) : null;
    },
    // every string of a record that is quoted as it stands
    all(o, f, where) { return typeof o === 'string' ? (r => r === null ? '' : typeof r === 'string' ? r : r.t)(G.say(null, o, f, where)) : Array.isArray(o) ? o.map(x => G.all(x, f, where)) : o && typeof o === 'object' ? Object.fromEntries(Object.entries(o).map(([k, v]) => [k, G.all(v, f, where)])) : o; },
    end() { const t = JSON.stringify(own, Object.keys(own).sort().flatMap(k => [k]).concat('words', 'where'), 1) + '\n', p = repo + '/page/why.json'; if (madeup) return Object.keys(own).length; if (!fs.existsSync(p) || fs.readFileSync(p, 'utf8') !== t) fs.writeFileSync(p, t); return Object.keys(own).length; },
    // nothing slips by: every string of a finished pack is looked at once more
    check(name, o, way = '') { const bad = []; const go = (v, w, ok) => { if (typeof v === 'string') { if (!ok && v.length > 12 && WHY.test(v)) bad.push(`${w}: ${v.slice(0, 90)}`); } else if (Array.isArray(v)) v.forEach((x, i) => go(x, `${w}[${i}]`, ok)); else if (v && typeof v === 'object') { if ('t' in v && v.w) return; for (const k in v) go(v[k], `${w}.${k}`, ok); } }; go(o, name + way, false); return bad; }
  };
  return G;
}
