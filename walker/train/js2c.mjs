// node train/js2c.mjs > build/core.h : the very text of src/core.js as C. Types follow the naming rule written at the top of core.js.
import fs from 'fs'; import { GAIT, STAIRS } from '../src/gaitdata.js';
const here = new URL('.', import.meta.url).pathname, src = fs.readFileSync(here + '../src/core.js', 'utf8').split('//<core>')[1].split('//</core>')[0];
const INT = /^[ijklnrb]\d?$/, arr = []; let out = [];
let s = src.replace(/\/\/.*$/gm, '').replace(/===/g, '==').replace(/!==/g, '!=').replace(/!==/g, '!=');
s = s.replace(/!==/g, '!=');
s = s.replace(/const (\w+) = new (Float64|Int32)Array\((\w+)\);/g, (_, n, t, c) => { arr.push([n, t]); return `static ${t === 'Int32' ? 'int' : 'double'} ${n}[${c}];`; });
s = s.replace(/^const ([A-Z]\w*) = (-?[\w.+-]+);|(?<=; )const ([A-Z]\w*) = (-?[\d.]+);/gm, (z, a, b, c, d) => { const n = a || c, x = b || d; return /^-?\d+$/.test(x) ? `enum { ${n} = ${x} };` : `static const double ${n} = ${x};`; });
// function heads: void when nothing is returned
const parts = s.split(/^function /m); s = parts[0] + parts.slice(1).map(b => { const m = b.match(/^(\w+)\(([^)]*)\)/), args = m[2].split(',').map(a => a.trim()).filter(Boolean).map(a => (INT.test(a) ? 'int ' : 'double ') + a); return `static ${/return [^;]/.test(b) ? 'double' : 'void'} ${m[1]}(${args.join(', ')})` + b.slice(m[0].length); }).join('');
s = s.replace(/\b(?:let|const) (\w+) =/g, (_, n) => (INT.test(n) ? 'int ' : 'double ') + n + ' =');
const heads = [...s.matchAll(/^(static (?:double|void) \w+\([^)]*\))/gm)].map(m => m[1] + ';').join('\n');
const G = GAIT.flatMap(g => ['th', 'kn', 'an', 'mh', 'mk', 'ma'].flatMap(k => Array.from({ length: 41 }, (_, j) => k === 'an' ? g.ft[j] - g.th[j] + g.kn[j] : g[k][j])));
const i0 = s.indexOf('static double clamp('), skip = new Set(['GT', 'GV', 'ST', 'CTMP', 'NTMP', 'SC', 'W', 'acc', 'CR', 'REC']);   // scratch and constants stay shared
const per = arr.filter(a => !skip.has(a[0]));
console.log(`#include <math.h>\n#include <string.h>\n#pragma GCC diagnostic ignored "-Wunused-variable"\nstatic inline double min(double a,double b){return a<b?a:b;}\nstatic inline double max(double a,double b){return a>b?a:b;}\n#define abs fabs\n#define toInt(x) ((int)(x))\n` + s.slice(0, i0).replace(/static (double|int) (?=\w+\[)/g, 'static thread_local $1 ') + heads + '\n' + s.slice(i0)
 + `\nstruct Env { ${per.map(([n, t]) => `${t === 'Int32' ? 'int' : 'double'} ${n}_[sizeof(${n})/sizeof(${n}[0])];`).join(' ')} };\nstatic void saveEnv(Env&e){${per.map(([n]) => `memcpy(e.${n}_,${n},sizeof(${n}));`).join('')}}\nstatic void loadEnv(const Env&e){${per.map(([n]) => `memcpy(${n},e.${n}_,sizeof(${n}));`).join('')}}\nstatic const double GT0[774]={${G.map(x => x.toString()).join(',')}};\nstatic const double GV0[3]={${GAIT.map(g => g.v).join(',')}};\nstatic const double ST0[505]={${STAIRS.flat().join(',')}};\nstatic void initConst(){memcpy(GT,GT0,sizeof(GT));memcpy(GV,GV0,sizeof(GV));memcpy(ST,ST0,sizeof(ST));}\n#undef abs`);
