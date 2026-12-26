// Into the material and back, for every kind that has a way: each stop drawn, no complaint, the leg afterwards as before.   node page/test/deep.mjs [--shots DIR] [--laptop]
import {open} from './browser.mjs'; import fs from 'fs';
const dir = process.argv.includes('--shots') ? process.argv[process.argv.indexOf('--shots') + 1] : null, wide = process.argv.includes('--laptop'), only = process.argv.filter(a => /\//.test(a) && /^[ksb]\w+\//.test(a)); let bad = 0; const ok = (t, y, more = '') => { console.log(`  ${y ? 'ok  ' : 'BAD '} ${t}${more ? ': ' + more : ''}`); if (!y) bad++; };
const {page, close, log} = await open({w: wide ? 1280 : 390, h: wide ? 800 : 844, s: 1, touch: !wide}); await page.evaluate(async () => { const s = __page.stage; s.pace = () => {}; s.move = 1; s.size(s.w, s.h); __page.hold = true; await __page.inside(); });
const before = await page.evaluate(() => { const P = __page; return P.leg.M.map(m => m.elements.reduce((a, b, i) => a + b * (i + 1), 0)); });
for (const key of only.length ? only : ['kdrive/magnet', 'kdrive/coil', 'kdrive/screw', 'socket/frame', 'battery/cell_oxide']) {
  const stops = await page.evaluate(async key => { const P = __page; await P.sink(key); const d = P.deep; for (let i = 0; i < 40 && d.fly; i++) d.tick(1e6 + i * 100); return d.D.stops.map(s => s.name); }, key);
  for (const spoil of [false, true]) for (let i = 0; i < stops.length; i++) {
    if (spoil && !(await page.evaluate(i => __page.deep.D.stops[i].key === __page.deep.D.spoilt, i))) continue;
    const r = await page.evaluate((i, spoil, n) => { const P = __page, d = P.deep, s = P.stage; d.run(Math.log(d.D.stops[i].k), 1000); for (let q = 0; q < 14; q++) d.tick(2e6 + q * 100); if (spoil) [...document.querySelectorAll('#acts button')].find(b => b.textContent === 'Leave this step out').click(); s.want = n; s.touch(); s.frame(0, d.focus); const moving = s.r.info.render.triangles; for (let q = 0; q < n + 1; q++) s.frame(q / 60, d.focus); return [document.querySelector('#name').textContent, document.querySelector('#text').textContent, document.querySelector('#bar span').textContent, d.k, moving]; }, i, spoil, dir ? 16 : 2);
    ok(`${stops[i]}${spoil ? ', step left out' : ''}`, r[1].length > 20 && r[4] < 1.5e6 && (spoil || r[0] === stops[i]), `${r[0]} | scale ${r[2]} | ${r[4]} triangles while it moves`); if (dir) { fs.mkdirSync(dir, {recursive: true}); await page.screenshot({path: `${dir}/${wide ? 'l' : 'p'}-${key.split('/')[1]}-${i}${spoil ? 'x' : ''}.png`}); }
  }
  const after = await page.evaluate(() => { const P = __page, d = P.deep; d.leave(); for (let q = 0; q < 200 && d.on; q++) d.tick(3e6 + q * 100); return [d.on, P.leg.M.map(m => m.elements.reduce((a, b, i) => a + b * (i + 1), 0)), document.querySelector('#name').textContent]; });
  ok('back out, every piece stands as before', !after[0] && after[1].every((x, i) => Math.abs(x - before[i]) < 1e-2), after[2]);
}
ok('no complaint from the browser', !log.length, log[0] || ''); await close(); console.log(bad ? `${bad} BAD` : 'all as it should be'); process.exit(bad ? 1 : 0);
