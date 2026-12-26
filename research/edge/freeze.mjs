// Freeze a committed walker and give it one hook. node freeze.mjs <commit>
// The hook changes nothing unless used; every anchor must be found exactly once or this stops.
import { execFileSync } from 'child_process'; import fs from 'fs'; import path from 'path'; import { fileURLToPath } from 'url';
const here = path.dirname(fileURLToPath(import.meta.url)), root = path.resolve(here, '../..');
const commit = execFileSync('git', ['-C', root, 'log', '-1', '--format=%h', process.argv[2] || 'HEAD', '--', 'page/src/walker.js']).toString().trim();
const show = f => execFileSync('git', ['-C', root, 'show', `${commit}:page/src/${f}`], { maxBuffer: 1e8 }).toString();
let s = show('walker.js');
const sub = (a, b) => { if (s.split(a).length !== 2) throw Error('anchor not found exactly once: ' + a); s = s.replace(a, () => b); };
sub("  dt: 0.0005,", "  hook: null, knee: null, soft: false,\n  dt: 0.0005,");
// knee: a torque law that takes over the powered knee (positive resists bending); null leaves the walker alone
sub("tk = motK + brk; ta = motA - sprA;", "if (c.knee) { motK = c.knee(kn, knv, l, t); brk = 0; } tk = motK + brk; ta = motA - sprA;");
sub("    // -- status\n", "    if (c.hook && !falling) c.hook({ t, legs, muscle, strength: c.strength, M, v, q, hs: able ? 1 : c.residualHip });\n    // -- status\n");
// EDGE "limits off": l.big multiplies the torque and speed the motors can give
sub("motorLim(-knv, TKm * fK, wK / fK, l.tk)", "motorLim(-knv, TKm * fK * (l.big || 1), wK / fK * (l.big || 1), l.tk)");
sub("motorLim(anv, TAm * fA, wA / fA, l.ta + sprA)", "motorLim(anv, TAm * fA * (l.big || 1), wA / fA * (l.big || 1), l.ta + sprA)");
// snapshot: every `let` at the walker's own level, plus the arrays and leg and contact records
const body = s.slice(s.indexOf('export function createWalker')), names = new Set();
for (const m of body.matchAll(/^  (?:const [^\n]*?; )?let ([^;]+);/gm)) for (const p of m[1].split(',')) { const n = p.trim().match(/^([A-Za-z_]\w*)/); if (n) names.add(n[1]); }
for (const n of ['every', 'k', 'mt', 'Math']) names.delete(n);   // constants and locals of one-line helpers
const L = [...names].join(', ');
sub("    raw: {", `    addObstacle,
    snap: () => structuredClone({ z: { ${L} }, q, v, hist, legs, PT: PT.map(p => ({ x: p.x, z: p.z, fx: p.fx, fz: p.fz, ax: p.ax, on: p.on, vx: p.vx })) }),
    load(o) { o = structuredClone(o); ({ ${L} } = o.z); q.set(o.q); v.set(o.v); hist.set(o.hist); legs.forEach((l, i) => { for (const k in l) delete l[k]; Object.assign(l, o.legs[i]); }); PT.forEach((p, i) => Object.assign(p, o.PT[i])); },
    raw: {`);
// soft: a braced body that only brakes (README-2, change 1). Until 1 s after the fall flag the hips brace against the trunk, and hips, sound knee and knee stops give no energy back
sub("      if (l.i === 1) { tauK = tk; tauA = ta; }", "      if (c.soft && falling && t - down < 1) { const z = 1 - 0.93 * sm((t - down - 0.5) / 0.7), rel = q[2 + l.th] - q[2 + TOR], rv = v[2 + l.th] - v[2 + TOR]; th = clamp((z * 60 * (0.8 - rel) - 8 * rv) * ms, -150 * ms, 150 * ms); if (th * hv > 0) th = 0; th -= 1.5 * ms * hv; if (hipA > 2.1 && hv > 0) th -= 800 * (hipA - 2.1); if (knv < 0) { if (l.i === 0 || able) { if (tk > 0) tk = 0; } else if (kn > 2.3) tk -= 800 * (kn - 2.3); } }\n      if (l.i === 1) { tauK = tk; tauA = ta; }");
const out = path.join(here, 'frozen', commit); fs.mkdirSync(out, { recursive: true });
fs.writeFileSync(path.join(out, 'walker.js'), s); fs.writeFileSync(path.join(out, 'walkerdata.js'), show('walkerdata.js')); fs.writeFileSync(path.join(out, 'package.json'), '{"type":"module"}\n');
fs.writeFileSync(path.join(out, 'walker.orig.js'), show('walker.js')); console.log(commit);
